#!/usr/bin/env python3
"""Check that the pinned nonzero-null Weyl, G4, and Rarita covectors are sufficient."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from math import isqrt
from pathlib import Path
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from replay_ordinary_null_weyl_dependencies import sha

P=1073741783
assert P%4==3 and all(P%d for d in range(3,isqrt(P)+1,2))


def mul(x,y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def get_rank(rows):
    M=np.array(rows,dtype=np.int64)%P
    assert M.ndim==3 and M.shape[2]==2
    rr,cc,d=rank(M,P)
    assert any(d)
    r,c,e=rank(M[np.ix_(rr,cc)],P)
    assert r==c==list(range(len(rr))) and e==d
    return {"rank":len(rr),"selected_rows":rr,"selected_columns":cc,"determinant":d}


def weyl():
    # On ker p coordinates are nine orthonormal transverse vectors followed by n.
    # Each e_a ± i e_b is a rotated null vector. Null translations then add t*n.
    pairs=list(combinations_with_replacement(range(10),2))
    rows=[]
    for a,b in combinations(range(9),2):
        for sign in (-1,1):
            for t in (-1,0,1):
                x=[(0,0)]*10
                x[a]=(1,0);x[b]=(0,sign);x[9]=(t,0)
                row=[tuple((2 if i!=j else 1)*u for u in mul(x[i],x[j])) for i,j in pairs]
                # An invariant trace shift contracts to zero, and gradients
                # restrict to zero on all of ker p.
                assert tuple(sum(row[pairs.index((i,i))][k] for i in range(9)) for k in range(2))==(0,0)
                rows.append(row)
    assert len(rows)==216
    return {**get_rank(rows),"quotient_dimension":54,"candidate_covectors":len(rows)}


def b4_vector(root,raise_):
    # Indices 0..7 denote ±e2,...,±e5; index 8 is the vector of
    # zero weight. Index 9 is a fixed null line in the momentum kernel.
    if root<3:
        c=[(2*root,2*root+2,1),(2*root+3,2*root+1,1)]
    else:
        c=[(6,8,1),(8,7,2)]
    return [(j,i,k) for i,j,k in c] if raise_ and root<3 else (
        [(8,6,2),(7,8,1)] if raise_ else c)


def b4_spinor(root,raise_):
    # Work in the 32-spinor basis. B4 ignores the boost bit 16,
    # keeping the two complete 16-dimensional spinors separate.
    res=[]
    for s in range(32):
        if root<3:
            bit=2-root
            mask=3<<bit
            if s&mask==1<<bit:res.append((s,s^mask,1))
        elif s&1==0:res.append((s,s^1,1))
    return [(b,a,c) for a,b,c in res] if raise_ else res


def wedge(t,d):
    if len(set(t))!=d:return None
    parity=sum(u>v for j,u in enumerate(t) for v in t[j+1:])%2
    return tuple(sorted(t)),(-1)**parity


def operator(basis,changes,tensor):
    ix={v:k for k,v in enumerate(basis)}
    entries=[]
    for i,row in enumerate(basis):
        z=[]
        for pos,before,after,k in changes:
            if tensor:
                if row[pos]!=before:continue
                new=list(row);new[pos]=after
                z.append((ix[tuple(new)],k))
            else:
                for j,x in enumerate(row):
                    if x!=before:continue
                    new=list(row);new[j]=after
                    term=wedge(new,len(row))
                    if term:z.append((ix[term[0]],k*term[1]))
        entries.append(z)
    return entries


def orbit(basis,seeds,actions):
    # Record actual nonzero elimination pivots, not just an enumeration
    # of words. Closure on the row-span is enough by linearity.
    n=len(basis)
    b=[None]*n
    fifo=[]
    def insert(row):
        r=np.asarray(row,dtype=np.int64)%P
        for j in range(n):
            t=int(r[j])
            if not t:continue
            if b[j] is None:
                b[j]=r*pow(t,-1,P)%P
                fifo.append(b[j])
                return
            r=(r-t*b[j])%P
    for seed in seeds:
        r=[0]*n;r[basis.index(seed)]=1
        insert(r)
    for r in fifo:
        for a in actions:
            z=[0]*n
            for i in np.flatnonzero(r):
                for j,c in a[i]:z[j]+=int(r[i])*c
            insert(z)
    return {"rank":len(fifo),"coordinate_pivots":[i for i,x in enumerate(b) if x is not None],
            "tested_actions":len(actions)}


def fourform():
    basis=list(combinations(range(10),3))
    changes=[[(0,*v) for v in b4_vector(k,r)] for k in range(4) for r in (False,True)]
    checks=[operator(basis,m,False) for m in changes]
    transverse=orbit(basis,[(0,2,4)],checks)
    # The null translation infinitesimally shifts a chosen transverse
    # coordinate by n; its action is well-defined on ker p.
    full=orbit(basis,[(0,2,4)],checks+[operator(basis,[(0,i,9,1)],False) for i in range(9)])
    return {**full,"transverse_rank":transverse["rank"],"quotient_dimension":120}


def rarita():
    basis=[(v,s) for v in range(10) for s in range(32)]
    acts=[]
    for k in range(4):
        for r in (False,True):
            # Covector actions are the transposes, with one common minus
            # sign irrelevant for the span. Polarization coordinates are
            # e10 (unique zero-weight transverse line) and the fixed null line.
            a=[(0,j,i,c) for i,j,c in b4_vector(k,r)]
            a.extend((1,j,i,c) for i,j,c in b4_spinor(k,r))
            acts.append(operator(basis,a,True))
    transverse=orbit(basis,[(8,0),(8,16)],acts)
    fixed=orbit(basis,[(9,0),(9,16)],acts)
    full=orbit(basis,[(8,0),(8,16),(9,0),(9,16)],acts)
    return {**full,"transverse_rank":transverse["rank"],"invariant_null_rank":fixed["rank"],
            "quotient_dimension":320}


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("weyl_source", "fourform_source", "rarita_source", "output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    w,g,r=(json.loads(path.read_text()) for path in (a.weyl_source,a.fourform_source,a.rarita_source))
    assert w["schema"]=="11d-ordinary-weyl-b5-highest-route-v1" and w["doubled_weight"]==[4,4,0,0,0]
    pcol=[row[0] for row in w["matched_cartesian_p_in_primal"]]
    assert pcol==[[1,2,0,1],[-1,2,0,1]]+[[0,1,0,1]]*9
    assert g["doubled_weight"]==[2,2,2,2,0]
    assert g["strict_A3_plan_sha256"]==r["strict_A3_plan_sha256"]
    assert r["raw_metric_vector_tests"]==["e10","e0+e1"] and r["spinor_weight_coordinate_tests"]==[0,16]
    W,G,R=weyl(),fourform(),rarita()
    assert [W["rank"],G["rank"],R["rank"]]==[54,120,320]
    assert (G["transverse_rank"],R["transverse_rank"],R["invariant_null_rank"])==(84,288,32)
    result={"schema":"11d-ordinary-nonzero-null-probe-span-certificate-v1","prime":P,
            "weyl":W,"four_form":G,"rarita":R,
            "null_momentum_cartesian":pcol,
            "scope":"Null stabilizer coverage of covectors on their entire ordinary curvature quotients. Rarita acts on the closed A3 gauge variation only after the G4 test.",
            "input_hashes":{q.name:sha(q) for q in (a.weyl_source,a.fourform_source,a.rarita_source)}}
    with a.output.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print("Ordinary null covector span dimensions: Weyl 54, G4 120, Rarita 320.")


if __name__=="__main__":
    main()
