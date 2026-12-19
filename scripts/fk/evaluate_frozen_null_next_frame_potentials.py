#!/usr/bin/env python3
"""Apply the literal strict matter extraction to the exact next-frame kernel."""

import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from solve_descendant_reduced_null_module import derivative, mul
from solve_descendant_prolongations import add, axpy, echelon
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_next_frame_fock import BUCKETS
from verify_primitive_curvature_local_resolution import clifford


@lru_cache(maxsize=None)
def action(sequence):
    """For each input index give its output index and exact Gaussian phase."""
    flip=0
    for d in sequence:
        flip^=1<<(d//2)
    dst=np.arange(256,dtype=np.int64)^flip
    real=np.zeros(256,dtype=np.int64)
    imag=np.zeros_like(real)
    for n,m in enumerate(dst):
        z=(1,0)
        y=int(m)
        for d in sequence:
            y,x=derivative(d,y)
            z=mul(z,x)
        assert y==n
        real[n],imag[n]=z
    return dst,real,imag


def bases(f):
    labels=f["frame_labels"]
    tags=f["frame_tags"]
    by_source=[[] for _ in labels]
    modes=[]
    for key,columns in sorted(f["sectors"].items()):
        sector,parity=map(int,key.split(":"))
        for basis in columns:
            seed=len(modes)
            norm=lcm(*(d for _,_,d in basis["entries"]))
            mode=[]
            for k,n,d in basis["entries"]:
                j,r=divmod(k,16)
                m=int(BUCKETS[sector^((tags[j]>>1)&7),parity][r])
                c=n*(norm//d)
                x,y=(0,c) if tags[j]&1 else (c,0)
                by_source[j].append((m,seed,x,y))
                mode.append((j,m,x,y))
            modes.append(mode)
    assert len(modes)==257
    return [np.array(x,dtype=np.int64).T for x in by_source],modes


def raw_templates(cl,plan,labels):
    assert plan[:8]==b"FKSTRA31"
    assert len(plan)==12+28*struct.unpack_from("<i",plan,8)[0]
    gamma=cl["gamma_columns"]
    Cinv=cl["C_inverse_columns"]
    by_vector=[[] for _ in range(11)]
    for j,(v,s,t,w) in enumerate(labels):
        by_vector[v].append((s,j,2))
        by_vector[0].append((t,j,w))
        by_vector[1].append((t,j,w))

    @lru_cache(maxsize=None)
    def gamma_c(mask,s):
        z,c=Cinv[s]
        c=-c
        for a in range(10,-1,-1):
            if mask>>a & 1:
                z,x=gamma[a][z]
                c*=x*(-1 if a==0 else 1)
        return z,c

    for m,kind,k,l,v,a,b in struct.iter_unpack("<7i",plan[12:]):
        if kind==2:
            continue # the scale was isolated and is zero
        if kind==1 and a not in (0,1):
            continue
        for s,j,h in by_vector[v]:
            f,c=gamma_c(l,s)
            if f>=16:
                continue
            if kind==1:
                yield m,j,(f,),b*h*c
            else:
                assert kind==0
                for e in range(16):
                    d,x=gamma_c(k,e)
                    if d<16:
                        yield m,j,(d,e,f),2*b*h*c*x


def evaluation(source,raw,dims):
    forms=sorted(sum(1<<x for x in a) for a in combinations(range(11),3))
    indices={m:i for i,m in enumerate(forms)}
    norm={}
    for m,j,word,c in raw:
        parity=sum(a<b for k,a in enumerate(word) for b in word[k+1:])%2
        mask=0
        for d in word:
            mask^=1<<d
        add(norm,(m,j,mask),-c if parity else c)
    out=np.zeros((len(forms),256,dims,2),dtype=np.int64)
    bound=max(int(np.abs(row[2:]).max()) for row in source)*sum(abs(c) for c in norm.values())
    assert bound<2**63
    for (m,j,mask),c in norm.items():
        word=tuple(d for d in range(15,-1,-1) if mask>>d&1)
        occ,sigs,sr,si=source[j]
        dst,pr,pi=action(word)
        i,o=indices[m],dst[occ]
        re=c*(sr*pr[occ]-si*pi[occ])
        im=c*(sr*pi[occ]+si*pr[occ])
        np.add.at(out[i,:,:,0],(o,sigs),re)
        np.add.at(out[i,:,:,1],(o,sigs),im)
    return forms,out,len(norm),bound


def direct_replay(modes,raw,forms,chosen,out):
    # Uncollected ordered-word evaluation on canaries, separate from PBW collection.
    md=defaultdict(list)
    for j,m,r,i in modes[chosen]:
        md[j].append((m,r,i))
    got={}
    for mask,j,seq,c in raw:
        if j not in md:
            continue
        dst,pr,pi=action(seq)
        for m,r,i in md[j]:
            k=(mask,int(dst[m]))
            w=(int(pr[m])*r-int(pi[m])*i,int(pr[m])*i+int(pi[m])*r)
            dest=got.setdefault(k,[0,0])
            for e in range(2):
                dest[e]+=c*w[e]
    for k,mask in enumerate(forms):
        for m in range(256):
            assert tuple(got.get((mask,m),(0,0)))==tuple(out[k,m,chosen].tolist())


def pure_gauge_curl(form_masks,values,k):
    index={m:i for i,m in enumerate(form_masks)}
    # For a null p=e0+e1, closure says entries at masks containing neither
    # axis vanish, and the two adjacent p-containing coefficients agree
    # when sorted relative to the remaining axes.
    expected_zero=0
    for m,j in index.items():
        axes=m&3
        if axes==0:
            assert not values[j].any()
            expected_zero+=1
        elif axes==1:
            assert np.array_equal(values[j],values[index[m^3]])
        elif k==1:
            raise AssertionError("unexpected vector mask")
    return expected_zero


def split_psi(cl,A,forms):
    gamma=cl["gamma_columns"]
    t=lambda v:clifford(gamma,v,False)
    w=lambda v:clifford(gamma,v,True)
    ps=np.zeros((352,256,A.shape[2],2),dtype=np.int64)
    peak=max(abs(int(A.min())),abs(int(A.max())))
    sum_bound=0
    # Strip the additional sqrt(i) and denominator 540 from psi.
    # On the spinor one-form, (T^2 W^2)^-1=(15 I-WT)/2160.
    # Apply only to nonzero A rows.
    for x,mask in enumerate(forms):
        if not A[x].any():
            continue
        for d in range(16):
            s,c=cl["C_inverse_columns"][d]
            z=t(t({(mask,s):c}))
            f={k:-15*y for k,y in z.items()}
            axpy(f,w(t(z)),1)
            sum_bound += peak*sum(abs(x) for x in f.values())
            assert sum_bound<2**63
            src,pr,pi=action((d,))
            re,im=A[x,src,:,0],A[x,src,:,1]
            ar=pr[src,None]*re-pi[src,None]*im
            ai=pi[src,None]*re+pr[src,None]*im
            for (fm,s),u in f.items():
                k=(fm.bit_length()-1)*32+s
                ps[k,:,:,0]+=u*ar
                ps[k,:,:,1]+=u*ai
    assert not ps[64:].any() and np.array_equal(ps[:32],ps[32:64])
    return ps,sum_bound


def exact_gaussian_rank(value_arrays):
    # Multiplication by a Gaussian matrix is Q-linear after adjoining
    # real/imaginary source coordinates. Its rational rank is twice its
    # Q(i) rank. Deduplication of exact rows is optional but cheap here.
    n=value_arrays[0].shape[2]
    rows=set()
    equation_rows=0
    for values in value_arrays:
        assert values.shape[2]==n
        for i,m in zip(*np.nonzero(np.any(values,axis=(2,3))),strict=True):
            a,b={},{}
            for j,(r,z) in enumerate(values[i,m].tolist()):
                if r:
                    a[j]=r
                    b[n+j]=r
                if z:
                    a[n+j]=-z
                    b[j]=z
            rows.add(tuple(sorted(a.items())))
            rows.add(tuple(sorted(b.items())))
            equation_rows+=1
    rank=len(echelon(dict(row) for row in sorted(rows,key=lambda r:(len(r),r))))
    assert rank%2==0
    return {"rank_Qi":rank//2,"realified_rank_Q":rank,
            "nonzero_output_component_rows":equation_rows,
            "distinct_realified_rows":len(rows)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("clifford",type=Path)
    p.add_argument("plan",type=Path)
    p.add_argument("basis",type=Path)
    p.add_argument("exact_replay",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    cl=json.loads(a.clifford.read_bytes())
    basis=json.loads(a.basis.read_bytes())
    replay=json.loads(a.exact_replay.read_bytes())
    assert replay["basis_sha256"]==sha(a.basis)
    assert basis["literal_input_sha256"]["null"]==sha(a.clifford)
    assert sha(a.plan)=="39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    src,modes=bases(basis)
    raw=list(raw_templates(cl,a.plan.read_bytes(),basis["frame_labels"]))
    forms,out,norm,bound=evaluation(src,raw,len(modes))
    canaries=(0,15,16,32,256)
    for n in canaries:
        direct_replay(modes,raw,forms,n,out)
    zero_rows=pure_gauge_curl(forms,out,3)
    psi,psi_bound=split_psi(cl,out,forms)
    ranks={"A3":exact_gaussian_rank([out]),"Rarita":exact_gaussian_rank([psi]),
           "joint":exact_gaussian_rank([out,psi])}
    info={
        "schema":"11d-frozen-null-next-frame-literal-matter-evaluation-v1",
        "input_sha256":{f.name:sha(f) for f in (a.clifford,a.plan,a.basis,a.exact_replay)},
        "basis_dimension":len(modes),
        "raw_terms":len(raw),"canonical_terms":norm,
        "output_bound":bound, "Rarita_output_bound":psi_bound,
        "exact_literal_potential_ranks":ranks,
        "ordered_word_canary_basis_indices":canaries,
        "exact_A3_cells":len(forms)*256*len(modes),
        "exact_Rarita_cells":352*256*len(modes),
        "nonzero_A3_cells":int(np.any(out!=0,axis=3).sum()),
        "nonzero_Rarita_cells":int(np.any(psi!=0,axis=3).sum()),
        "A3_nonzero_basis_columns":np.flatnonzero(np.any(out,axis=(0,1,3))).tolist(),
        "Rarita_nonzero_basis_columns":np.flatnonzero(np.any(psi,axis=(0,1,3))).tolist(),
        "A3_and_Rarita_curls_zero":True,
        "A3_zero_transverse_chart_rows":zero_rows,
        "scope":"Fixed strict extraction and common active Clifford field in the next boosted block. All outputs tested are literal potentials before their gauge quotient.",
    }
    a.output.write_text(json.dumps(info,indent=2)+"\n")
    print({k:v for k,v in info.items() if "columns" not in k})


if __name__=="__main__":
    main()
