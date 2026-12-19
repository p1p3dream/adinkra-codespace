#!/usr/bin/env python3
"""Replay selected literal four-form rows of the orthogonal-pair stabilizer bases."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path

import numpy as np

import check_frozen_Maxwell_metric_cleared_top as oracle
from check_frozen_pair_metric_residual import FIELDS, METRIC_PIN, MOM, setup
from evaluate_frozen_Maxwell_top_metric import wedge_sign
from seal_frozen_universal_pair_kernels import solve
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def residues(A,p,i):
    fac=1
    while not np.array_equal(A*fac,(A*fac).round()):
        fac*=2
        assert fac<=1<<20
    Z=A*fac
    return ((Z.real.astype(np.int64)+i*Z.imag.astype(np.int64))*pow(fac,-1,p))%p


def field_matmul(A,B,p):
    assert A.shape[-1]*int(np.max(A,initial=0))*int(np.max(B,initial=0))<2**52
    X=A.astype(np.float64)@B.astype(np.float64)
    assert np.array_equal(X,X.round())
    return X.astype(np.int64)%p


def transform_bank(C,L,Sd,H,p,return_arrays=False):
    c=field_matmul(H.T,C,p)
    l=field_matmul(field_matmul(H.T,L,p),Sd.T,p)
    # An alternating three-index tensor can be transformed one index at
    # a time. This avoids 4960 independent expanding exterior transforms
    # and has a checked exact integer envelope in all three 32-term folds.
    a,b,cidx=np.array(oracle.TRI,dtype=np.int64).T
    X=np.zeros((320,32,32,32),dtype=np.int64)
    xyz=(a,b,cidx)
    for v in permutations(range(3)):
        sg=(-1)**(int(v[0]>v[1])+int(v[0]>v[2])+int(v[1]>v[2]))
        X[:,xyz[v[0]],xyz[v[1]],xyz[v[2]]]=c if sg>0 else (-c)%p
    for axis in (1,2,3):
        X=np.moveaxis(field_matmul(np.moveaxis(X,axis,-1).copy(),Sd.T,p),-1,axis)
    B=X[:,a,b,cidx]
    del X

    # Independent sparse exterior on literal columns of the transformed bank.
    idx=oracle.IDX
    nonzero=[[(int(a),int(Sd[d,a])) for a in np.flatnonzero(Sd[d])] for d in range(32)]
    for j in (0,1,5,31,77,255,1000,2001,3000,4048,4958,4959):
        word=oracle.TRI[j]
        row=np.zeros(320,dtype=np.int64)
        for u in product(*(nonzero[d] for d in word)):
            (a,x),(b,y),(c0,z)=u
            if a!=b and b!=c0 and a!=c0:
                s=(-1)**(int(a>b)+int(a>c0)+int(b>c0))
                row+=(s*x*y*z%p)*c[:,idx[tuple(sorted((a,b,c0)))]]
        assert np.array_equal(row%p,B[:,j])
    if return_arrays:
        return B,l
    return [[(word,int(B[h,j])) for j,word in enumerate(oracle.TRI) if B[h,j]]+[
             ((int(d),),int(l[h,d])) for d in np.flatnonzero(l[h])]
            for h in range(320)]


def action(B,p):
    by=tuple(tuple((int(j),int(B[d,j])) for j in np.flatnonzero(B[d])) for d in range(32))
    def left(x,d,fac,out):
        if not x&(1<<d):
            out[x|(1<<d)]+=fac*wedge_sign(d,x)
        for j,c in by[d]:
            if x&(1<<j):
                out[x^(1<<j)]+=fac*c*wedge_sign(j,x)
    def seq(word,seq):
        v={word:1}
        for d in reversed(seq):
            out=defaultdict(int)
            for x,c in v.items():
                left(x,d,c,out)
            v=out
        return v
    @lru_cache(maxsize=1<<18)
    def apply(word,ops):
        res=seq(word,ops)
        if len(ops)==3:
            a,b,c=ops
            for d,k in ((c,-B[a,b]),(b,B[a,c]),(a,-B[b,c])):
                if k:
                    left(word,d,int(k),res)
        return tuple(sorted((w,v%p) for w,v in res.items() if v%p))
    checks=0
    for j in range(40):
        word=((1<<(17+j%16))-1)^(1<<(j*7%32))
        a=j%29
        ops=(a,a+1,a+3)
        direct=defaultdict(int)
        for q in permutations(ops):
            sign=(-1)**(int(q[0]>q[1])+int(q[0]>q[2])+int(q[1]>q[2]))
            for w,c in seq(word,q).items():
                direct[w]+=sign*c
        assert dict(apply(word,ops))=={w:v*pow(6,-1,p)%p for w,v in direct.items() if v%p}
        checks+=1
    return apply,checks


def run(stage,bases,cl_path,metric_path,plan,out,grades,forms,primes,fibre_only=None):
    cl_bytes=cl_path.read_bytes(); metric_bytes=metric_path.read_bytes(); basis_bytes=bases.read_bytes()
    assert sha256(cl_bytes).hexdigest()==GAMMA_PIN and sha256(metric_bytes).hexdigest()==METRIC_PIN
    assert sha256(plan.read_bytes()).hexdigest()==oracle.PLAN_SHA
    cl=json.loads(cl_bytes);met=json.loads(metric_bytes)
    _,_,_,_,S,_,H=action_basis(cl)
    inv=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(cl["C_inverse_columns"]): charge[i,j]=-c
    # Exact metric setup checks that the frozen pair is in the actual
    # supertranslation chart. No change to the frozen Clifford operator.
    _,_,_,B,_,_=setup(cl,met)
    B=B/2
    Br=1j*np.einsum("a,aij->ij",MOM,charge@gamma_matrices(cl))/2
    assert np.array_equal(S.T@Br@S,B)
    bs=json.loads(basis_bytes)
    raw=(stage/"manifest.json").read_bytes()
    opposite=bs["schema"]=="11d-frozen-opposite-null-pair-polynomial-extension-stage-v1"
    sector=bs["sector"] if opposite else bs["schema"].split("-")[2]
    if opposite:
        assert raw==basis_bytes and bs["carrier"]=="frame"
    else:
        assert bs["stage_sha256"]==sha256(raw).hexdigest()
    src=[]
    for k in sorted(set(grades)):
        if opposite:
            x=json.loads((stage/f"g{k}.labels.json").read_bytes())
            src.append((k,x["word_frame_fibre_addresses"],bs["bands"][str(k)]["rank_results"]))
        else:
            x=json.loads((stage/f"g{k}-labels.json").read_bytes())
            src.append((k,x["input_masks_frame_weyl" if sector=="Einstein" else "input_masks_frame_rarita"],bs["bands"][str(k)]["fields"]))
    assert all(len(set(t))==3 and not set(t)&{1,2} for t in forms)
    out.mkdir(exist_ok=False,parents=True)
    results={}
    for p in primes:
        i=FIELDS[p]; assert i*i%p==p-1
        oracle.P,oracle.I,oracle.P2_INV=p,i,pow(2,-1,p)
        br,mom,sd,h=(residues(z,p,i) for z in (Br,MOM,inv,H[1:].reshape(320,320)))
        apply,checks=action(residues(B,p,i),p)
        by={}; cols_all=[]
        keys=[]
        for f in forms:
            form=sum(1<<v for v in f)
            C,L,_=oracle.make_bank(cl,plan,form,br,mom)
            routes=transform_bank(C,L,sd,h,p)
            @lru_cache(maxsize=1<<14)
            def loc(m,H):
                part=defaultdict(int)
                for ops,c in routes[H]:
                    for w,v in apply(m,ops):
                        part[w]+=c*v
                return tuple((w,v%p) for w,v in part.items() if v%p)
            bank=[]
            for r,labels,fields in src:
                for ix,c in enumerate(fields[str(p)]["kernel_sparse_columns"]):
                    ans=defaultdict(int)
                    for k,v in c:
                        m,frame,fibre=labels[k]
                        if fibre_only is not None and fibre!=fibre_only:
                            continue
                        for w,d in loc(m,frame):
                            ans[w,fibre]+=v*d
                    bank.append({(form,*k):v%p for k,v in ans.items() if v%p})
            if not cols_all:
                cols_all=bank
            else:
                for old,new in zip(cols_all,bank,strict=True):old.update(new)
            by[str(f)]={"literal_G_rows":len(set().union(*bank)),"source_word_frame_coordinates":loc.cache_info().currsize}
            keys+=list(set().union(*bank))
        labels=sorted(set(keys)); inv_labels={k:i for i,k in enumerate(labels)}
        rows=[{} for _ in labels]
        for k,d in enumerate(cols_all):
            for pos,n in d.items():rows[inv_labels[pos]][k]=n
        rank=solve(rows,len(cols_all),p)
        packet={"entries_by_literal_row":rows,"row_G_form_word_fibre_labels":labels}
        packed=json.dumps(packet,separators=(",",":"),sort_keys=True).encode()+b"\n"
        (out/f"rows-{p}.json").write_bytes(packed)
        results[str(p)]={"fields_i":i,"row_payload_sha256":sha256(packed).hexdigest(),
                         "spot_checked_independent_CAR_slices":checks,
                         "exact_independent_exterior_transform_columns_per_form":12,
                         "by_lifted_form":by,**rank}
        print(sector,p,len(labels),len(cols_all),rank["rank"],flush=True)
    result={"schema":"11d-frozen-pair-selected-fourform-residual-canary-v1","sector":sector,
            "opposite_pair_polynomial_values":opposite,
            "passive_coefficient_fibre_only":fibre_only,
            "PBW_input_degrees":grades,"literal_form_rows":[[1,*f] for f in forms],
            "stabilizer_basis_sha256":sha256(basis_bytes).hexdigest(),"input_plan_sha256":oracle.PLAN_SHA,
            "fields":results,"full_residual_computed":False,"rarita_curvature_computed":False}
    (out/"receipt.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for n in ("stage","bases","clifford","metric","plan","output"):
        p.add_argument(n,type=Path)
    p.add_argument("--grades",type=int,nargs="+",required=True)
    p.add_argument("--form",type=int,nargs=3,action="append",required=True)
    p.add_argument("--prime",type=int,choices=tuple(FIELDS),action="append")
    p.add_argument("--fibre",type=int)
    a=p.parse_args()
    run(a.stage,a.bases,a.clifford,a.metric,a.plan,a.output,a.grades,[tuple(sorted(f)) for f in a.form],a.prime or FIELDS,a.fibre)
