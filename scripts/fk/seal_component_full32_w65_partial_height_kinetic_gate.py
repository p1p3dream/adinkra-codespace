#!/usr/bin/env python3
"""Exact Lorentz restriction test of the constant kinetic in safe W65 height bands."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

from sympy import Matrix

from seal_component_euler_action_signature import sha
from seal_component_full32_lorentz_character_gate import RHO, dim
from seal_component_full32_spin10_branching import ZERO, add, convolve, weight_sum


def seal(line, partial, minimum):
    w65, lifted, moved=(json.loads(p.read_bytes()) for p in (line,partial,minimum))
    assert lifted["source_sha256"]["uniform_W65"]==sha(line)
    assert w65["real_multiplicity"]==65
    assert moved["by_parity"]["even"]["minimum_total_timelike_gauge_rank"]==17929
    signs=list(product((-1,1),repeat=5))
    spin=[w for w in signs if prod(w)==1]
    vec=[tuple(2*z if i==j else 0 for i in range(5)) for j in range(5) for z in (-1,1)]
    mt=Counter(weight_sum(x) for x in combinations_with_replacement(vec,2))
    mt[ZERO]-=1
    assert sum(mt.values())==54
    weyl=[]
    for p in permutations(range(5)):
        s=(-1)**sum(p[i]>p[j] for i,j in combinations(range(5),2))
        for z in signs:
            weyl.append((tuple(RHO[i]-z[i]*RHO[p[i]] for i in range(5)),s*prod(z)))
    assert len({w for w,_ in weyl})==3840
    groups=((4,12),(6,10),(8,))
    records={}
    for group in groups:
        fc=Counter()
        for k in group:
            fc.update(weight_sum(x) for x in combinations(spin,k))
        ct=convolve(fc,mt)
        for v,n in ct.items():
            assert ct[v[:-1]+(-v[-1],)]==n
            for i in range(4):
                assert ct[v[:i]+(v[i+1],v[i])+v[i+2:]]==n
        expansion={}
        for ws in combinations_with_replacement(range(0,1+max(w[0] for w in ct),2),5):
            w=ws[::-1]
            coeff=sum(s*ct[add(w,x)] for x,s in weyl)
            if coeff:
                expansion[w]=coeff
        assert sum(dim(w)*n for w,n in expansion.items())==sum(ct.values())
        records[group]=(sum(ct.values()),expansion)
    checks=[]
    for k in (1,2,3):
        for keep in combinations(groups,k):
            c=Counter()
            for b in keep:
                c.update(records[b][1])
            neg=[{"double_highest":w,"coefficient":n,"B5_dimension":dim(w)}
                 for w,n in sorted(c.items()) if n<0]
            assert neg
            checks.append({"selected_bands":keep, "nondegenerate_even_rank":sum(records[b][0] for b in keep),
                           "negative_B5_terms":neg})
    fixed=next(row for row in checks if row["selected_bands"]==((8,),))
    assert fixed["nondegenerate_even_rank"]==lifted["raised_even_dimension"]==694980
    assert records[(8,)][1][(2,0,0,0,0)]==-4 and len(fixed["negative_B5_terms"])==20
    pos=w65["squared_positive_RS_embedding_norm"]
    neg=w65["squared_negative_RS_embedding_norm"]
    # Relative invariant Ward scalar on 1, 10, 54, read from the
    # authenticated old scalar, metric and gamma-traceless spinor.
    M=Matrix(((1,0,0),(0,0,1),(0,-neg,pos)))
    assert (pos,neg)==(6,5) and M.inv()*Matrix((1,1,1))==Matrix((1,1,1))
    return {
        "schema":"11d-W65-partial-raise-constant-kinetic-Lorentz-gate-v1",
        "source_sha256":{"W65_line":sha(line),"partial_height":sha(partial),"minimum_moving_gauge":sha(minimum)},
        "Weyl_denominator_terms":len(weyl),
        "all_safe_positive_full_band_unions":checks,
        "relative_Ward_scalar_equations":[list(map(int,row)) for row in M.tolist()],
        "unique_relative_Ward_scalars":[1,1,1],
        "scope":"exact partial raised timelike arrows and literal old kinetic in fixed quotient frames; split homogeneous gauges and finite fixed Lorentz raw fields, no obstruction to arbitrary changed timelike jets or action contract"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("line","partial","minimum","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.line,a.partial,a.minimum)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
