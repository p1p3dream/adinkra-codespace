#!/usr/bin/env python3
"""Count the exact little-group row envelope for the divided curvature comparison."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb
from pathlib import Path

from count_frozen_physical_anchor_packets import B4RHO, B4WEYL


ZERO=(0,)*4
SPIN=tuple(product((-1,1),repeat=4))
VEC=(ZERO,)+tuple(tuple(d if i==j else 0 for i in range(4)) for j in range(4) for d in (-2,2))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def tensor(a,b):
    out=Counter()
    for x,i in a.items():
        for y,j in b.items():out[plus(x,y)]+=i*j
    return out


def ext(l,h):
    return Counter(tuple(map(sum,zip(*w,strict=True))) if h else ZERO for w in combinations(l,h))


def multiplicity(x,y,mu):
    shell=plus(mu,B4RHO)
    score=sum(k*sum(a*x[minus(minus(shell,w),v)] for v,a in y.items()) for w,k in B4WEYL)
    assert score>=0
    return score


def run(anchor):
    raw=anchor.read_bytes(); a=json.loads(raw)
    assert a["full_orthogonal_pair_curvature_residual_is_zero"]
    pack=Counter(SPIN)
    vec=Counter(VEC)
    ext3=ext(VEC,3); spinv=tensor(pack,vec)
    sym2=Counter(plus(x,y) for x,y in combinations_with_replacement(VEC,2))
    assert [sum(t.values()) for t in (ext3,spinv,sym2)]==[84,144,45]
    assert multiplicity(Counter({ZERO:1}),spinv-pack,(3,1,1,1))==1
    assert multiplicity(Counter({ZERO:1}),sym2-Counter({ZERO:1}),(4,0,0,0))==1
    sym2p=tensor(sym2,pack)
    table={k:ext(SPIN,min(k,16-k)) for k in range(17)}
    assert all(sum(v.values())==comb(16,k) for k,v in table.items())
    rows={}
    for sector,mu,parity in (("Einstein",(4,0,0,0),0),("Rarita",(3,1,1,1),1)):
        bands=[]
        for r in range(15,33):
            A=multiplicity(table[r-16],ext3,mu) if r>=16 and r%2==parity else 0
            B=multiplicity(table[r-16],spinv,mu) if r>=16 and r%2!=parity else 0
            H1=multiplicity(table[r-15],sym2p,mu) if r<=31 and r%2==parity else 0
            H2=multiplicity(table[r-16],vec,mu) if r>=16 and r%2==parity else 0
            if any((A,B,H1,H2)):
                bands.append({"PBW_degree":r,"fourform":A,"rarita_full_vector_spinor":B,
                              "metric_one_missing_radical":H1,"metric_one_dual_null_leg":H2})
        totals={k:sum(b[k] for b in bands) for k in bands[0] if k!="PBW_degree"}
        rows[sector]={"coefficient_highest_weight_doubled":mu,"bands":bands,"totals":totals}
    return {"schema":"11d-frozen-divided-pair-Spin9-output-envelope-v1","divisor_proof_sha256":sha256(raw).hexdigest(),
            "sections":rows,"simultaneous_equations_or_rank_applied":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("divisor_proof",type=Path); p.add_argument("output",type=Path)
    a=p.parse_args()
    proof=run(a.divisor_proof)
    with a.output.open("x") as out:
        json.dump(proof,out,indent=2,sort_keys=True)
        out.write("\n")
