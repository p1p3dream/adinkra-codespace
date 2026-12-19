#!/usr/bin/env python3
"""Exact signed Lorentz packing in the tail-safe W65 mid-degree sector."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import RHO, ZERO, add, convolve, weight_sum
from seal_component_full32_w65_minimum_moving_gauge import B5_DIM, d5_block_dim, inventory, restrict


# Bit 0: positive on even |mu|. Bit 1: negative on even |mu|.
PRIMAL={
    ((4,4,4,0,0),0):1,((6,4,2,0,0),0):1,((6,4,2,0,0),1):1,
    ((6,4,2,2,0),1):1,((6,4,4,2,0),0):1,((4,4,2,2,2),0):2,
    ((8,4,0,0,0),0):1,((6,4,2,2,2),1):1,((8,2,2,2,2),0):1,
}
DUAL={
    (0,(4,2,2,2,2)):13442,(0,(4,4,2,0,0)):33033,(0,(6,2,2,2,2)):72358,
    (0,(6,4,4,2,0)):20449,(0,(8,0,0,0,0)):3630,
    (1,(2,2,2,2,2)):5115,(1,(4,2,0,0,0)):1144,(1,(4,2,2,2,0)):3718,
    (1,(4,4,2,0,0)):7865,(1,(4,4,2,2,0)):45617,(1,(4,4,4,2,0)):23595,
    (1,(6,4,0,0,0)):24024,(1,(6,4,2,2,0)):100815,
    (1,(6,4,4,0,0)):26026,(1,(8,2,2,2,0)):62810,
}


def capacity():
    spin=[w for w in product((-1,1),repeat=5) if prod(w)==1]
    vec=[tuple(s if i==j else 0 for i in range(5)) for j in range(5) for s in (-2,2)]
    sym=Counter(weight_sum(c) for c in combinations_with_replacement(vec,2))
    sym[ZERO]-=1
    degrees=(4,6,8,10,12)
    fock=Counter()
    for j in degrees:
        fock.update(weight_sum(x) for x in combinations(spin,j))
    weyl=[]
    for p in permutations(range(5)):
        s=1-2*(sum(i>j for i,j in combinations(p,2))%2)
        for t in spin:
            weyl.append((tuple(RHO[i]-t[i]*RHO[p[i]] for i in range(5)),s))
    ans={}
    for sign,c in enumerate((convolve(fock,sym),fock+convolve(fock,Counter(vec)))):
        for w,n in c.items():
            assert c[w[:-1]+(-w[-1],)]==n
        total=0
        for ws in combinations_with_replacement(range(0,1+max(w[0] for w in c),2),5):
            w=ws[::-1]
            n=sum(s*c[add(w,v)] for v,s in weyl)
            assert n>=0
            if n:
                ans[(sign,w)]=n
                total+=n*d5_block_dim(w)
        assert total==sum(c.values())
    return ans


def oriented_column(w,s):
    return tuple((s^(sum(v)//2%2),v) for v in restrict(w))


def seal(line, minimum, failed):
    w65,raw,gate=(json.loads(p.read_bytes()) for p in (line,minimum,failed))
    assert gate["source_sha256"]["W65_line"]==sha(line)
    assert gate["source_sha256"]["minimum_moving_gauge"]==sha(minimum)
    assert w65["negative_vector_RS_multiplicities_by_chirality"]==[2,2]
    caps=capacity()
    upper=sum(d5_block_dim(w)*n for (s,w),n in caps.items())
    cols={}
    for w in inventory(upper):
        if w[-1]%2:
            continue
        for sign in (0,1):
            a=oriented_column(w,sign)
            if all(v in caps for v in a):
                cols[(w,sign)]=a
    assert len(cols)==27 and set(PRIMAL)<=set(cols) and set(DUAL)<=set(caps)
    used=Counter()
    support=Counter()
    for (w,s),n in PRIMAL.items():
        support[w]+=n
        for v in cols[(w,s)]:
            used[v]+=n
    assert all(n<=caps[v] for v,n in used.items())
    assert all(sum(DUAL.get(v,0) for v in a)>=B5_DIM(w) for (w,s),a in cols.items())
    count=sum(B5_DIM(w)*n for w,n in support.items())
    signs=[sum(n*d5_block_dim(w) for (s,w),n in used.items() if s==j) for j in (0,1)]
    assert sum(signs)==sum(DUAL[v]*caps[v] for v in DUAL)==count==597509
    original=raw["by_parity"]["even"]
    base=Counter({tuple(a["weight"]):a["copies"] for a in original["auxiliary_raw_minimizer"]})
    extra=support-base
    increase=sum(B5_DIM(w)*n for w,n in extra.items())
    assert increase==228943
    gauge=original["minimum_total_timelike_gauge_rank"]+increase
    # For this candidate choose the raised module as a fixed invariant
    # direct summand. Both positive-degree B derivatives land there.
    n=w65["generic_line_even_odd"][0]
    boost_cap=2*(gauge+count)
    assert gauge==246872 and boost_cap==1688762 and n>boost_cap
    return {
        "schema":"11d-W65-safe-signed-constant-kinetic-pack-v1",
        "source_sha256":{k:sha(p) for k,p in (("W65_line",line),("minimum_moving_gauge",minimum),("positive_height_gate",failed))},
        "safe_full_Fock_degree_support":[4,6,8,10,12],
        "signed_candidate_columns":len(cols),
        "safe_capacities":[[s,w,n] for (s,w),n in sorted(caps.items())],
        "maximal_rank_in_declared_safe_sector":count,
        "original_pairing_inertia_on_raised_module":signs,
        "constant_kinetic_inertia_on_raised_module":signs[::-1],
        "signed_B5_raised_modules":[[w,s,n,B5_DIM(w)] for (w,s),n in sorted(PRIMAL.items())],
        "dual_prices":[[s,w,n] for (s,w),n in sorted(DUAL.items())],
        "added_even_raw_modules":[[w,n,B5_DIM(w)] for w,n in sorted(extra.items())],
        "added_even_raw_dimensions":increase,
        "new_even_raw_dimensions":original["minimum_total_raw_dimension"]+increase,
        "new_even_gauge_rank":gauge,
        "even_boost_rank_cap_when_raised_support_is_an_invariant_raw_summand":boost_cap,
        "boost_rank_shortfall_for_the_candidate":n-boost_cap,
        "scope":"signed Ward K0 and actual safe timelike line; specified invariant-raised-summand raw split is boost-obstructed; no general mixed-line or Lorentz/null claim"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("line","minimum","failed","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.line,a.minimum,a.failed)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
