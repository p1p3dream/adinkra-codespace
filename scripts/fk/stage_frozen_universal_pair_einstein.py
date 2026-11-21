#!/usr/bin/env python3
"""Compile literal Einstein ordered-pair stabilizer equations without a dense ambient array."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from count_frozen_Maxwell_top_packet import ZERO, plus
from count_frozen_physical_anchor_packets import minus
from stage_frozen_Maxwell_top_intertwiners import action_basis, columns, gamma_matrices
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN, operators


def half_masks(spin):
    half=[]
    for start in (0,16):
        out=[defaultdict(list) for _ in range(17)]
        z=[ZERO]*(1<<16)
        for m in range(1<<16):
            if m:
                bit=m&-m
                z[m]=plus(z[m^bit],spin[start+bit.bit_length()-1])
            out[m.bit_count()][z[m]].append(m<<start)
        half.append(out)

    @lru_cache(None)
    def masks(r,w):
        a,x=divmod(r-w[0],2)
        b=r-a
        if x or not 0<=a<=16 or not 0<=b<=16:
            return ()
        A,B=half[0][a],half[1][b]
        if len(A)>len(B):
            A,B=B,A
        return tuple(left|right for k,l in A.items() for left in l for right in B.get(minus(w,k),()))

    return masks


def weyl_fibre(vw,gram,roots):
    transverse=[i for i,w in enumerate(vw) if not w[0]]
    g=gram[np.ix_(transverse,transverse)].real.astype(np.int64)
    assert np.array_equal(g,gram[np.ix_(transverse,transverse)]) and g[0,0]==1
    pairs=list(combinations_with_replacement(range(len(transverse)),2))[1:]
    assert len(pairs)==44
    basis=[]
    for j,k in pairs:
        T=np.zeros((len(transverse),)*2,dtype=np.int64)
        T[j,k]=T[k,j]=1
        T[0,0]-=int((T*g).sum())
        basis.append(T)
    coeff=[]
    weights=[plus(vw[transverse[j]],vw[transverse[k]]) for j,k in pairs]
    for delta,_,L,_ in roots:
        L=L[np.ix_(transverse,transverse)]
        assert not np.any(L.T@g+g@L)
        image=[L@T+T@L.T for T in basis]
        mat=np.array([[T[i,j] for i,j in pairs] for T in image],dtype=np.int64).T
        for v,T in zip(mat.T,image,strict=True):
            assert np.array_equal(sum(x*B for x,B in zip(v,basis,strict=True)),T)
        cc=columns(mat)
        assert all(plus(weights[a],delta)==weights[b] for a,col in enumerate(cc) for b in col)
        coeff.append(cc)
    return weights,coeff,pairs


def rarita_fibre(fixture,sw,vw,roots):
    _,_,_,_,spin,V,_=action_basis(fixture)
    eta=np.array([-1]+[1]*10)
    gamma=gamma_matrices(fixture)*eta[:,None,None]
    iso=np.einsum("ab,aij->bij",V,gamma)
    sd=spin.conj().T/np.sum(np.abs(spin)**2,axis=0).round()[:,None]
    trans=[i for i,w in enumerate(vw) if not w[0]]
    active=[i for i,w in enumerate(sw) if w[0]==1]
    assert len(trans)==9 and len(active)==16 and not (iso[1]@spin[:,active]).any()
    Gamma=np.array([(sd@iso[i]@spin)[np.ix_(active,active)] for i in trans])
    g0=Gamma[0]
    assert np.array_equal(g0@g0,np.eye(16))
    labels=[(i,j) for i in range(1,len(trans)) for j in range(16)]
    weights=[plus(vw[trans[i]],(0,*sw[active[j]][1:])) for i,j in labels]
    basis=[]
    for i,j in labels:
        x=np.zeros((len(trans),16),dtype=np.complex128)
        x[i,j]=1; x[0]=-(g0@Gamma[i])[:,j]
        assert not np.einsum("aij,aj->i",Gamma,x).any()
        basis.append(x)
    coeff=[]
    for delta,S,L,_ in roots:
        S=S[np.ix_(active,active)]
        L=L[np.ix_(trans,trans)]
        result=[L@x+x@S.T for x in basis]
        assert all(not np.einsum("aij,aj->i",Gamma,x).any() for x in result)
        mat=np.array([[x[i,j] for i,j in labels] for x in result]).T
        assert not mat.imag.any() and np.array_equal(mat.real,mat.real.round())
        for c,x in zip(mat.T,result,strict=True):
            assert np.array_equal(sum(v*q for v,q in zip(c,basis,strict=True)),x)
        nz=columns(mat.real.astype(np.int64))
        assert all(plus(weights[a],delta)==weights[b] for a,col in enumerate(nz) for b in col)
        coeff.append(nz)
    return weights,coeff,labels


def root_column(mask,h,b,S,H,B):
    z=mask
    while z:
        bit=z&-z; z^=bit
        for other,v in S[bit.bit_length()-1].items():
            ob=1<<other
            if not (mask&ob):
                exp=(mask&(max(bit,ob)-min(bit,ob))&~min(bit,ob)).bit_count()
                yield (mask^bit^ob,h,b),v*(-1)**exp
    for j,v in H[h].items():
        yield (mask,j,b),v
    for j,v in B[b].items():
        yield (mask,h,j),v


def exact_small(rows, n, entries, root_ids):
    a=[[Fraction(0) for _ in range(n)] for _ in range(rows)]
    for j,col in enumerate(entries):
        for i,x in col.items():
            a[i][j]=Fraction(x)
    rank=0; piv=[]
    for j in range(n):
        i=next((p for p in range(rank,rows) if a[p][j]),None)
        if i is None:
            continue
        a[i],a[rank]=a[rank],a[i]
        d=a[rank][j]; a[rank]=[x/d for x in a[rank]]
        for p in range(rows):
            if p!=rank and a[p][j]:
                d=a[p][j]; a[p]=[x-d*y for x,y in zip(a[p],a[rank],strict=True)]
        rank+=1; piv.append(j)
    kernel=[]
    for i in set(range(n))-set(piv):
        x=[Fraction(0)]*n; x[i]=Fraction(1)
        for j,row in zip(piv,a,strict=False):
            x[j]=-row[i]
        residual=[sum(col.get(k,0)*t for col,t in zip(entries,x,strict=True)) for k in range(rows)]
        assert not any(residual)
        kernel.append([str(v) for v in x])
    return {"rank_over_Q":rank,"right_kernel":kernel,"root_rows_used":len(root_ids)}


def stage(fixture, inventory, dest, degrees, sector):
    sw,vw,hw,gram,roots=operators(fixture)
    bw,coeff,basis=(weyl_fibre(vw,gram,roots) if sector=="Einstein" else rarita_fibre(fixture,sw,vw,roots))
    masks=half_masks(sw)
    nzroots=[(columns(S),columns(H),C) for (_,S,_,H),C in zip(roots,coeff,strict=True)]
    dest.mkdir(exist_ok=False,parents=True)
    result={}
    for band in next(x["bands"] for x in inventory["root_action_slots"] if x["sector"]==sector):
        r=band["PBW_degree"]
        if r not in degrees:
            continue
        target=band["doubled_input_weight_without_common_p_line"]
        keys=sorted((m,i,j) for i,a in enumerate(hw) for j,b in enumerate(bw) for m in masks(r,minus(target,plus(a,b))))
        assert len(keys)==band["Cartan_input_dimension_before_stabilizer"]
        rows={}; entries=[]
        for m,h,b in keys:
            col=defaultdict(int)
            for i,op in enumerate(nzroots):
                for k,v in root_column(m,h,b,*op):
                    key=(i,*k)
                    col[rows.setdefault(key,len(rows))]+=v
            entries.append({k:v for k,v in col.items() if v})
        order=sorted(rows,key=rows.get)
        labels={"root_output_labels":order}
        if sector=="Einstein":
            labels.update(input_masks_frame_weyl=keys,transverse_weyl_pair_slots=basis)
        else:
            labels.update(input_masks_frame_rarita=keys,transverse_rarita_slots=basis)
        (dest/f"g{r}-labels.json").write_text(json.dumps(labels,separators=(",",":"))+"\n")
        data=b"".join(struct.pack("<IIi",i,j,v) for j,col in enumerate(entries) for i,v in sorted(col.items()))
        (dest/f"g{r}-signed-coo.bin").write_bytes(data)
        item={"rows":len(rows),"columns":len(keys),"signed_entries":len(data)//12,"sha256":sha256(data).hexdigest(),
              "required_kernel_dimension":band["new_covariants"]}
        if len(keys)<=16:
            result_exact=exact_small(len(rows),len(keys),entries,rows)
            assert len(result_exact["right_kernel"])==band["new_covariants"]
            item["verified_small_kernel"]=result_exact
        result[str(r)]=item
        print(r,item,flush=True)
    assert set(map(int,result))==set(degrees)
    return result


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","inventory","output"):
        p.add_argument(k,type=Path)
    p.add_argument("degrees",type=int,nargs="+")
    p.add_argument("--sector",choices=("Einstein","Rarita"),default="Einstein")
    a=p.parse_args()
    blob=a.clifford.read_bytes()
    assert sha256(blob).hexdigest()==GAMMA_PIN
    inputs=a.inventory.read_bytes()
    z=stage(json.loads(blob),json.loads(inputs),a.output,a.degrees,a.sector)
    (a.output/"manifest.json").write_text(json.dumps({"schema":f"11d-frozen-{a.sector}-pair-stabilizer-stage-v1",
        "inventory_sha256":sha256(inputs).hexdigest(),"bands":z,"literal_frozen_curvature_applied":False},
        sort_keys=True,indent=2)+"\n")
