#!/usr/bin/env python3
"""Lift a common three-prime modular X5 kernel to rational candidates, not proofs."""

import argparse
from fractions import Fraction
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from certify_physical_x5_joint_block_minor import PRIMES, READOUT, digest, mul, require, sub


def rref_vectors(sparse, p):
    a=[]
    for v in sparse:
        row=[(0,0)]*77
        seen=set()
        for j,x,y in v:
            require(0<=j<77 and j not in seen and 0<=x<p and 0<=y<p and (x or y),
                    "bad sparse modular kernel")
            row[j]=(x,y)
            seen.add(j)
        require(seen,"zero modular basis vector")
        a.append(row)
    piv=[]
    for j in range(77):
        n=len(piv)
        pivot=next((i for i in range(n,len(a)) if any(a[i][j])),None)
        if pivot is None:
            continue
        a[n],a[pivot]=a[pivot],a[n]
        x,y=a[n][j]
        inv=pow((x*x+y*y)%p,-1,p)
        a[n]=[mul(z,(x*inv%p,-y*inv%p),p) for z in a[n]]
        for i,row in enumerate(a):
            if i==n or not any(row[j]):
                continue
            f=row[j]
            a[i]=[sub(z,mul(f,w,p),p) for z,w in zip(row,a[n])]
        piv.append(j)
    require(len(piv)==len(sparse),"dependent modular kernel basis")
    return piv,a


def crt(values, moduli):
    m=prod(moduli)
    x=0
    for a,p in zip(values,moduli):
        n=m//p
        x+=a*n*pow(n,-1,p)
    return x%m,m


def bounded_fraction(x,m):
    """Unique fraction in the square of radius floor(sqrt((m-1)/2))."""
    if x==0:
        return Fraction(0)
    h=isqrt((m-1)//2)
    r0,r1=m,x
    t0,t1=0,1
    while r1>h:
        q=r0//r1
        r0,r1=r1,r0-q*r1
        t0,t1=t1,t0-q*t1
    if not t1 or abs(t1)>h or gcd(r1,t1)!=1 or gcd(t1,m)!=1:
        return None
    value=Fraction(r1,t1)
    return value if (value.numerator-x*value.denominator)%m==0 else None


def lift(artifact, refined, free_only=False):
    require(artifact["schema"] in {"11d-physical-x5-source-gauge-degree-resolved-rank-v1",
                                   "11d-physical-x5-B5-repaired-family-rank-v1"}
            and artifact["readout_sha256"]==READOUT and artifact["source_columns"]==77,
            "wrong frozen rank artifact")
    bases=[]
    for p in PRIMES:
        (field,)=[f for f in artifact["fields"] if f["prime"]==p]
        target=([2,5],None) if free_only else ([1,2,5],[0,1])
        (q,)=[c for c in field["cases"] if (c["gauge_source_degrees"],c["vector_zero_momenta"])==target]
        key="complete_modular_kernel_after_refinement" if refined else "certified_complete_modular_joint_kernel"
        require(q.get(key) is not None,f"{p}: complete requested kernel not authenticated")
        rank_key="joint_rank_with_fused_lowest_refinement_lower_bound" if refined else "joint_rank_lower_bound"
        require(len(q[key])==77-q[rank_key],f"{p}: inconsistent rank and kernel")
        bases.append(rref_vectors(q[key],p))
    piv=bases[0][0]
    if any(a[0]!=piv for a in bases):
        return {"status":"inconsistent-modular-pivots","pivots_by_prime":[a[0] for a in bases]}
    candidates=[]
    failed=[]
    for k in range(len(piv)):
        vector={}
        for j in range(77):
            uv=[]
            for part in range(2):
                x,m=crt([b[k][j][part] for _,b in bases],PRIMES)
                z=bounded_fraction(x,m)
                if z is None:
                    failed.append([k,j,part])
                else:
                    require(all(z.numerator*pow(z.denominator,-1,p)%p==b[k][j][part]
                                for p,(_,b) in zip(PRIMES,bases)), "CRT lift failed replay")
                uv.append(z)
            if all(z is not None for z in uv) and any(uv):
                vector[j]=uv
        if failed:
            continue
        denominator=lcm(*(z.denominator for uv in vector.values() for z in uv))
        integer=[(j,int(x*denominator),int(y*denominator)) for j,(x,y) in vector.items()]
        g=0
        for _,x,y in integer:
            g=gcd(g,gcd(x,y))
        candidates.append([[j,x//g,y//g] for j,x,y in integer])
    if failed:
        return {"status":"insufficient-rational-reconstruction","unlifted_cells":failed,"pivot_columns":piv}
    return {
        "status":"conditional-rational-candidates" if candidates else "zero-modular-kernel",
        "pivot_columns":piv,"integer_basis_candidates":candidates,
        "source_columns_in_support":sorted({j for v in candidates for j,_,_ in v}),
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("rank",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--refined",action="store_true")
    p.add_argument("--free-only",action="store_true")
    a=p.parse_args()
    blob=a.rank.read_bytes()
    answer=lift(json.loads(blob),a.refined,a.free_only)
    answer.update(schema="11d-physical-x5-conditional-rational-kernel-lift-v1",
                  rank_sha256=digest(blob),primes=PRIMES,refined=a.refined,
                  scope="Rational candidate lift only. Its vanishing over characteristic zero requires literal operator verification.")
    with a.output.open("x") as out:
        json.dump(answer,out,indent=2,sort_keys=True)
        out.write("\n")
    print(json.dumps(answer))
