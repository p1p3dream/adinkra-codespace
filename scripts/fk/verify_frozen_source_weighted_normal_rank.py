#!/usr/bin/env python3
"""Exact weighted-rank-profile setup for the full frozen normal symbol."""

import argparse
from collections import Counter
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path
import random

from verify_frozen_full_source_normal_factorization import det, rank, val


def convolve(a,b):
    c=Counter()
    for x,n in a.items():
        for y,m in b.items():
            c[x+y]+=n*m
    return dict(sorted(c.items()))


def profile_from_prefix(R,beta,alpha):
    """Return q exponents from northwest prefix rank table."""
    assert len(R)==len(beta)+1 and all(len(row)==len(alpha)+1 for row in R)
    assert not any(R[0]) and all(not x[0] for x in R)
    assert sorted(beta)==beta and sorted(alpha,reverse=True)==alpha
    out=Counter()
    for i,b in enumerate(beta,1):
        for j,a in enumerate(alpha,1):
            step=R[i][j]-R[i-1][j]-R[i][j-1]+R[i-1][j-1]
            assert step>=0
            if step:
                assert b>=a and (b-a)%4==0
                out[(b-a)//4]+=step
    assert sum(out.values())==R[-1][-1]
    return dict(sorted(out.items()))


def toy_controls():
    # Rank-profile prediction versus determinantal divisors, with zeros,
    # distinct residue sectors and both repeated and unequal weights.
    rng=random.Random(90)
    prime=5
    trials=120
    checked=0
    for t in range(trials):
        m,n=3+(t%3),3+(t//3)%3
        beta=sorted(rng.randrange(-4,5)*2 for _ in range(m))
        alpha=sorted((rng.randrange(-5,4)*2 for _ in range(n)),reverse=True)
        C=[[rng.randrange(-2,3) if b>=a and (b-a)%4==0 else 0 for a in alpha] for b in beta]
        R=[[rank([rr[:j] for rr in C[:i]],prime) for j in range(n+1)] for i in range(m+1)]
        expected=profile_from_prefix(R,beta,alpha)
        D=[[x*prime**((b-a)//4) if x else 0 for a,x in zip(alpha,rr,strict=True)]
           for b,rr in zip(beta,C,strict=True)]
        discovered=Counter()
        prev=0
        for k in range(1,min(m,n)+1):
            vv=min(val(det([[D[i][j] for j in js] for i in ii]),prime)
                   for ii in combinations(range(m),k) for js in combinations(range(n),k))
            if vv>=10000:
                break
            discovered[vv-prev]+=1
            prev=vv
            checked+=1
        assert expected==discovered
    return {"determinantal_divisor_toy_controls":trials,"nonzero_toy_factors_checked":checked}


def verify(root):
    folder=root/"physical-dual-typed-first-local-gauge-20261119"
    high=folder/"frozen-null-full-source-high-grades.json"
    prev=folder/"frozen-full-source-normal-factorization.json"
    h=json.loads(high.read_bytes())
    p=json.loads(prev.read_bytes())
    pbw={-2*r:comb(16,r)*(1<<16) for r in range(17)}
    # Before the relative frame dilation: vector-spinor boost weights
    # -3,-1,1,3. Remove the two 16-dimensional Clifford traces.
    angular=convolve({-2:1,0:9,2:1},{-1:16,1:16})
    angular[-1]-=16
    angular[1]-=16
    assert angular=={-3:16,-1:144,1:144,3:16}
    source_ext={e-1:n for e,n in angular.items()}
    source_ext[0]+=1 # independent scale
    a=convolve(pbw,source_ext)
    hbar={0:45,2:9,4:1}
    abar={2:84,4:36} # dilation tau^2 and 9+1 quotient vector
    psibar={2:144,4:160,6:16}
    targets={k:convolve(pbw,v) for k,v in
             {"ordinary_metric":hbar,"ordinary_fourform":abar,"ordinary_rarita":psibar}.items()}
    b=Counter()
    for v in targets.values():
        b.update(v)
    assert sum(a.values())==321*(1<<32)
    assert sum(b.values())==495*(1<<32)
    assert p["normal_full_source_largest_finite_exponent_upper_bound"]==11
    profiles=[]
    ceiling=0
    for i in (0,2):
        ax=sorted((e for e in a if e%4==i),reverse=True)
        bx=sorted(e for e in b if e%4==i)
        assert len(ax)==len(bx)==10
        kmax=max((x-y)//4 for x in bx for y in ax)
        ceiling=max(ceiling,kmax)
        profiles.append({"tau_exponent_mod_4":i,"row_weights_ascending":bx,
                         "column_weights_descending":ax,"maximum_finite_normal_exponent":kmax})
    assert ceiling==10
    matches=[]
    for g in (31,33,35):
        k=-g-1
        z=h["kernel_counts_on_a_minimal_Clifford_column"][str(g)]
        assert a[k]==z["source"]*256
        assert b[k]==z["curvature_rank"]*256
        matches.append({"null_source_grade":g,"tau_weight":k,"regular_source_columns":a[k],
                        "exact_unit_pivots":z["curvature_rank"]*256})
    return {
        "schema":"11d-frozen-source-weighted-normal-rank-profile-v1",
        "scope":"Full ordinary curvature source symbol on the smooth mass-shell divisor; no extra hook or nonlinear equations.",
        "input_sha256":{str(x.relative_to(root)):hashlib.sha256(x.read_bytes()).hexdigest() for x in (high,prev)},
        "normal_coordinate":"q=tau^4",
        "scalar_and_frame_source_counts_by_tau_weight":a,
        "quotient_target_counts_by_tau_weight":targets,
        "prefix_rank_grids":profiles,
        "full_source_largest_finite_normal_exponent_upper_bound":ceiling,
        "verified_unit_diagonal_packet_matches":matches,
        **toy_controls(),
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    result=json.dumps(verify(a.results),indent=2,sort_keys=True)+"\n"
    if a.output:
        a.output.write_text(result)
    else:
        print(result,end="")
