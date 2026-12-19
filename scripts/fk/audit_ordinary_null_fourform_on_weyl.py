#!/usr/bin/env python3
"""Rank the measured ordinary null G4 residuals on the exact Weyl kernel."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd,lcm,prod
from pathlib import Path
import json
import numpy as np

from audit_ordinary_null_weyl_rank import rank,mul
from extend_ordinary_weyl_null_prime_replay import check,rows,solve
from reconstruct_physical_x5_scalar_candidates import bounded_fraction,crt
from replay_ordinary_null_weyl_dependencies import P,sha


def lift(solutions,primes,piv,j):
    dependence={j:(1,0)}
    for i,k in enumerate(piv):
        z=[bounded_fraction(*crt([int(-solutions[p][i,j,t])%p for p in primes],primes))
           for t in range(2)]
        if any(x is None for x in z):return None
        if any(z):dependence[k]=tuple(z)
    return dependence


def flatten(basis,coeff):
    reduced={}
    for j,(a,b) in coeff.items():
        for k,x,y in basis[j]:
            r,i=reduced.get(k,(0,0))
            reduced[k]=r+a*x-b*y,i+a*y+b*x
    den=lcm(*(x.denominator for v in reduced.values() for x in v))
    flat=[(k,int(r*den),int(i*den)) for k,(r,i) in sorted(reduced.items()) if r or i]
    g=gcd(*(x for _,r,i in flat for x in (r,i)))
    return [[k,r//g,i//g] for k,r,i in flat]


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("weyl","route","output"):p.add_argument(k,type=Path)
    p.add_argument("replays",nargs="+",type=Path)
    a=p.parse_args()
    w=json.loads(a.weyl.read_text())
    assert w["schema"]=="11d-ordinary-null-Weyl-characteristic-zero-exact-rank-v1"
    basis={v["free_column"]:v["vector"] for v in w["kernel_basis"]}
    cases={};pins={}
    for j in sorted(basis):
        for root in a.replays:
            c=root/f"dep{j}"/"sealed.json"
            if not c.is_file():continue
            r=json.loads(c.read_text())
            assert r["free_column"]==j and r["curvature"]=="four-form" and r["combination"]==basis[j]
            assert r["cards_and_plan_hashes"][a.route.name]==sha(a.route)
            assert int(r["integer_coefficient_bound"])<prod(P)
            assert int(r["primorial"])==prod(P)
            assert {p for p in map(int,r["counts_by_prime"])}==set(P)
            packet=c.with_name("residual.jsonl")
            assert sha(packet)==r["cards_and_plan_hashes"]["residual.jsonl"]
            ps=[json.loads(x) for x in packet.read_text().splitlines()]
            assert [q["prime"] for q in ps]==P
            assert all(q["routes"]==2618 and not q["errors"] for q in ps)
            counts={q["prime"]:sum(q["all_nonzero_rows_by_PBW_degree_0_32"]) for q in ps}
            assert counts=={int(p):v for p,v in r["counts_by_prime"].items()}
            assert r["characteristic_zero_identity"]==(not any(counts.values()))
            assert j not in cases
            cases[j]=c.parent
            pins[j]={"certificate_sha256":sha(c),"counts":counts,"projections":{}}
    assert cases
    fields={}; matrices={}; cols=sorted(cases)
    for p in P:
        data=[]
        for j in cols:
            v,h=rows(cases[j],p,0)
            if not pins[j]["counts"][p]:assert not np.any(v)
            pins[j]["projections"][p]=h
            data.append(v)
        A=np.stack(data,axis=1)
        ri,ci,det=rank(A,p)
        names=[cols[j] for j in ci]
        if ci:
            rr,cc,d=rank(A[np.ix_(ri,ci)],p)
            assert rr==cc==list(range(len(ci))) and d==det and any(d)
        fields[p]={"rank":len(ci),"pivot_free_columns":names,"buckets":ri,"determinant":det}
        matrices[p]=A
    n=max(r["rank"] for r in fields.values())
    selected=next(p for p,r in fields.items() if r["rank"]==n)
    names=fields[selected]["pivot_free_columns"]
    common=[p for p,r in fields.items() if r["pivot_free_columns"]==names]
    pi=[cols.index(j) for j in names]
    vectors=[];failed=[]
    if n and len(common)>=3:
        inv={p:solve(matrices[p],p,pi,fields[p]["buckets"]) for p in common}
        for i,j in enumerate(cols):
            if i in pi:continue
            c=lift(inv,common,pi,i)
            if c is None:
                failed.append(j)
                continue
            coord=flatten({i:[[i,1,0]] for i in range(len(cols))},c)
            if not all(check(matrices[p],p,coord) for p in P):
                failed.append(j)
                continue
            vectors.append({"free_column":j,"vector":flatten({i:basis[k] for i,k in enumerate(cols)},c),
                            "coordinates_in_measured_Weyl_kernel":[[cols[k],x,y] for k,x,y in coord],
                            "literal_known_zero":not any(pins[j]["counts"].values())})
    exact_zeros=[j for j in cols if not any(pins[j]["counts"].values())]
    result={"schema":"11d-ordinary-null-G4-on-exact-Weyl-kernel-v1",
            "weyl_seal_sha256":sha(a.weyl),"scale_completed_route_sha256":sha(a.route),
            "covered_free_columns":cols,"exact_zero_basis_columns":exact_zeros,
            "unmeasured_free_columns":sorted(set(basis)-set(cols)),
            "joint_rank_characteristic_zero_lower_bound":w["rank_characteristic_zero"]+n,
            "exact_rank_on_measured_weyl_directions":n if n==len(cols)-len(exact_zeros) else None,
            "fields":fields,"per_basis_measurement":pins,"failed_projected_lifts":failed,"vectors":vectors,
            "scope":"Ordinary Weyl and G4 at pure null momentum; projected lifts other than pinned literal zeros require a full replay."}
    with a.output.open("x") as f:json.dump(result,f,indent=2,sort_keys=True);f.write("\n")
    print("measured",len(cols),"of",len(basis),"G4 rank lower bound",n,
          "literal zero basis directions",len(exact_zeros),"projected lifts",len(vectors),"failed lifts",failed)


if __name__=="__main__":
    main()
