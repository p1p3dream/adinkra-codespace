#!/usr/bin/env python3
"""Exact primal/dual certificate allowing gauge types that are only D5 modules."""
from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

from seal_component_euler_action_signature import sha
from seal_component_full32_lorentz_character_gate import dim as b5_dim


# Exact dual prices on D5 types, with +/- last coordinate grouped together.
# The final verifier below uses no optimization package.
DUAL = {
    "even": {
        (4,0,0,0,0):65,(4,2,0,0,0):364,(4,2,2,2,0):3003,(4,2,2,2,2):1287,
        (4,4,2,2,0):8580,(4,4,2,2,2):4290,(4,4,4,0,0):7865,(4,4,4,2,0):7150,
        (4,4,4,4,0):8580,(6,2,2,0,0):6764,(6,2,2,2,0):5633,(6,4,2,0,0):25905,
        (6,4,2,2,0):28765,(6,4,2,2,2):66417,(6,4,4,2,2):174373,(6,6,2,0,0):37401,
        (6,6,2,2,0):70707,(8,2,2,2,2):75162,(8,4,0,0,0):28369,(8,4,2,0,0):76043,
        (8,4,2,2,2):310828,(8,4,4,0,0):117073,(10,2,2,0,0):74382,
        (10,2,2,2,0):91763,(12,0,0,0,0):6942,
    },
    "odd": {
        (3,1,1,1,1):320,(3,3,3,1,1):3520,(3,3,3,3,1):1760,(5,1,1,1,1):1440,
        (5,3,1,1,1):8480,(5,3,3,1,1):16512,(5,3,3,3,1):23264,(5,5,3,1,1):66528,
        (5,5,3,3,1):53856,(7,3,1,1,1):35520,(7,3,3,1,1):70752,(7,3,3,3,3):158016,
        (7,5,1,1,1):102400,(7,5,3,1,1):273248,(9,3,1,1,1):111936,
        (9,3,3,1,1):233760,(11,1,1,1,1):62304,
    }
}
B5_DIM = lru_cache(None)(b5_dim)
D5_RHO = (8,6,4,2,0)


@lru_cache(None)
def d5_block_dim(w):
    p = tuple(x+y for x,y in zip(w,D5_RHO))
    d = prod(Fraction(p[i]**2-p[j]**2,D5_RHO[i]**2-D5_RHO[j]**2)
             for i,j in combinations(range(5),2))
    assert d.denominator == 1 and d > 0
    return int(d)*(2 if w[-1] else 1)


@lru_cache(None)
def restrict(w):
    # Orthogonal branching, in doubled weights. Each group at nonzero
    # last coordinate represents both choices of sign, once each.
    out = tuple(product(*(range(w[i+1],w[i]+1,2) for i in range(4)),
                        range(w[-1]%2,w[-1]+1,2)))
    assert sum(d5_block_dim(v) for v in out) == B5_DIM(w)
    return out


def inventory(limit):
    todo = deque([(0,)*5])
    seen = set(todo)
    while todo:
        a = todo.popleft()
        w = tuple(2*sum(a[i:4])+a[4] for i in range(5))
        if B5_DIM(w)>limit:
            # Each positive-root Weyl factor in Dynkin coordinates is
            # weakly increasing along this branch.
            continue
        yield w
        for j in range(5):
            b = tuple(x+(j==i) for i,x in enumerate(a))
            if b not in seen:
                todo.append(b)
                seen.add(b)


def load(rows):
    ans = Counter({tuple(e["twice_highest_weight"]):e["copies"] for e in rows})
    assert all(B5_DIM(tuple(e["twice_highest_weight"]))==e["dimension"] for e in rows)
    return ans


def br(char):
    ans = Counter()
    for w,n in char.items():
        for v in restrict(w):
            ans[v] += n
    return ans


def show(char, dim):
    return [{"weight":w,"copies":n,"dimension":dim(w)}
            for w,n in sorted(char.items()) if n]


def seal(source):
    src = json.loads(source.read_bytes())["quotient_character_repair_with_intrinsic_old_raw_summands"]
    ans = {}
    for parity,key in enumerate(("even","odd")):
        row = src[key]
        prior = load(row["auxiliary_raw"])
        neg = load(row["auxiliary_gauge_character"])
        old = load(row["old_raw"])
        target = br(prior)
        target.subtract(br(neg))
        assert min(target.values())>=0
        target = +target
        target_dim = sum(d5_block_dim(w)*n for w,n in target.items())
        cap = sum(B5_DIM(w)*n for w,n in prior.items())
        slack = cap-target_dim
        assert slack == row["minimal_auxiliary_gauge_rank_with_actual_B5_character"]
        cands = []
        considered = 0
        for w in inventory(cap):
            if w[-1]%2 != parity:
                continue
            considered += 1
            support = set(restrict(w))
            if support.isdisjoint(target):
                continue
            if sum(d5_block_dim(v) for v in support.difference(target))>slack:
                continue
            cands.append(w)

        primal = prior.copy()
        if parity==0:
            primal[(4,0,0,0,0)] += 1
            primal[(2,2,2,2,0)] -= 1
            primal[(4,4,0,0,0)] -= 1
        assert min(primal.values())>=0
        primal = +primal
        assert set(primal).issubset(cands)
        gauge = br(primal)
        gauge.subtract(target)
        assert min(gauge.values())>=0
        rank = sum(d5_block_dim(w)*n for w,n in gauge.items())
        cost = sum(B5_DIM(w)*n for w,n in primal.items())
        assert cost == target_dim+rank and cost<=cap
        dual = DUAL[key]
        assert set(dual).issubset(target) and min(dual.values())>=0
        margins = [B5_DIM(w)-sum(dual.get(v,0) for v in restrict(w)) for w in cands]
        assert min(margins)>=0
        lower = sum(target[w]*n for w,n in dual.items())
        assert lower == cost
        ordinary_gauge = row["total_gauge_rank_at_timelike"]-slack
        ans[key] = {
            "target_D5_types":len(target), "target_dimension":target_dim,
            "old_auxiliary_cost_cap":cap, "B5_weights_before_pruning":considered,
            "certified_candidate_columns":len(cands),
            "dual_prices":[[w,n] for w,n in sorted(dual.items())],
            "dual_cost":lower, "minimum_auxiliary_raw_dimension":cost,
            "minimum_auxiliary_gauge_rank":rank,
            "minimum_total_timelike_gauge_rank":rank+ordinary_gauge,
            "minimum_total_raw_dimension":cost+sum(B5_DIM(w)*n for w,n in old.items()),
            "auxiliary_raw_minimizer":show(primal,B5_DIM),
            "auxiliary_gauge_D5_character":show(+gauge,d5_block_dim),
        }
    pair = [ans[p]["minimum_auxiliary_gauge_rank"] for p in ("even","odd")]
    assert pair == [17873,32]
    deficit = 2129920//2-ans["even"]["minimum_total_timelike_gauge_rank"]
    assert deficit==1047031
    return {"schema":"11d-W65-minimum-B5-raw-with-D5-only-gauge-v1",
            "source_sha256":sha(source), "by_parity":ans,
            "projected_return_derivative_rank_sum_bound_at_minimum_even_gauge":deficit,
            "scope":"finite Lorentz raw representations retaining intrinsic old direct summands and fixed W65 quotient; arbitrary D5 moving gauge; no Lorentz Q or null spectrum"}


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    for field in ("source","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.source)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
