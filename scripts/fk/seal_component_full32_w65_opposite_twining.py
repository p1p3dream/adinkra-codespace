#!/usr/bin/env python3
"""Spin(9) twined-character obstruction for the repaired W65 raw fields."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import prod
from pathlib import Path

from seal_component_euler_action_signature import sha
from seal_component_full32_spin10_branching import add


RHO4=(7,5,3,1)
RHO5=(9,7,5,3,1)
ZERO=(0,)*4


def nonzero(c):
    return {w:n for w,n in c.items() if n}


def multiply(a,b):
    c=Counter()
    for w,n in a.items():
        for v,m in b.items():
            c[add(w,v)]+=n*m
    return nonzero(c)


@lru_cache(None)
def alternant(q):
    c=Counter()
    for p in permutations(q):
        s=1-2*(sum(x<y for x,y in combinations(p,2))%2)
        for signs in product((-1,1),repeat=len(p)):
            c[tuple(x*y for x,y in zip(p,signs))]+=s*prod(signs)
    return c


def divide_square(c,j):
    """Divide by (x_j+x_j^-1)^2, checking zero remainder exactly."""
    c=Counter(c)
    ans=Counter()
    lo=min(v[j] for v in c)
    hi=max(v[j] for v in c)
    for e in range(hi,lo+3,-1):
        for w,n in list(c.items()):
            if w[j]!=e or n==0:
                continue
            ans[w[:j]+(e-2,)+w[j+1:]]+=n
            for i,z in ((0,1),(-2,2),(-4,1)):
                c[w[:j]+(e+i,)+w[j+1:]]-=n*z
    assert not any(c.values())
    return nonzero(ans)


def decompose(a):
    out={}
    for w,n in a.items():
        if w[0]>w[1]>w[2]>w[3]>0 and n:
            k=tuple(x-y for x,y in zip(w,RHO4))
            assert k[0]>=k[1]>=k[2]>=k[3]>=0
            out[k]=n
    # Confirm that the dominant coefficients give all terms in the
    # shifted alternating Laurent polynomial, not merely its support.
    recovered=Counter()
    for w,n in out.items():
        for v,s in alternant(add(w,RHO4)).items():
            recovered[v]+=n*s
    assert nonzero(recovered)==nonzero(a)
    return out


@lru_cache(None)
def b4_dim(w):
    v=add(w,RHO4)
    out=prod(Fraction(x,y) for x,y in zip(v,RHO4))
    out*=prod(Fraction(v[i]**2-v[j]**2,RHO4[i]**2-RHO4[j]**2)
              for i,j in combinations(range(4),2))
    assert out.denominator==1
    return int(out)


def raw_twining(rows):
    n=Counter()
    for row in rows:
        w=tuple(row.get("weight",row.get("twice_highest_weight")))
        for v,a in alternant(add(w,RHO5)).items():
            assert v[0]%2==1
            # With x_1=i the numerator is imaginary. Drop the factor i.
            n[v[1:]]+=row["copies"]*a*(1-2*((v[0]//2)&1))
    assert not any(x%2 for x in n.values())
    a={v:x//2 for v,x in n.items() if x}
    for j in range(4):
        a=divide_square(a,j)
    return decompose(a)


def quotient_twining():
    f={ZERO:1}
    for tail in product((-1,1),repeat=3):
        w=(1,)+tail
        f=multiply(f,{w:1,tuple(-v for v in w):-1})
    v9=Counter({ZERO:1})
    for j in range(4):
        for u in (2,-2):
            v9[tuple(u if i==j else 0 for i in range(4))]=1
    tau10=v9.copy()
    tau10[ZERO]-=1
    tau54=Counter(add(a,b) for a,b in combinations_with_replacement(v9,2))
    tau54.subtract(v9)
    tau=({ZERO:1},tau10,tau54)
    return [decompose(multiply(multiply(f,q),alternant(RHO4))) for q in tau]


def show(char):
    return [{"double_highest":w,"signed_multiplicity":n,"B4_dimension":b4_dim(w)}
            for w,n in sorted(char.items()) if n]


def seal(minimum, previous, partial, kinetic):
    opt,prior,line,k=(json.loads(p.read_bytes()) for p in (minimum,previous,partial,kinetic))
    assert k["source_sha256"]["partial_height"]==sha(partial)
    assert k["source_sha256"]["minimum_moving_gauge"]==sha(minimum)
    assert line["raised_positive_Fock_degree"]==8
    assert raw_twining([{"weight":[2,0,0,0,0],"copies":1}])=={(2,0,0,0):1,ZERO:-2}
    old=prior["quotient_character_repair_with_intrinsic_old_raw_summands"]["even"]
    now=opt["by_parity"]["even"]
    q=quotient_twining()
    ans={}
    selected=((8,4,2,2),(10,2,2,2))
    assert [b4_dim(w) for w in selected]==[54675,32725]
    for v in selected:
        assert [z.get(v,0) for z in q]==[0,0,-1]
    for key,rows,g in (
        ("minimum",now["auxiliary_raw_minimizer"],now["minimum_total_timelike_gauge_rank"]),
        ("older_repair",old["auxiliary_raw"],old["total_gauge_rank_at_timelike"]),
    ):
        r=raw_twining(rows+old["old_raw"])
        assert [r[v] for v in selected]==[-1,1]
        checks=[]
        for signs in product((-1,1),repeat=3):
            d=Counter(r)
            for t,s in zip(q,signs):
                d.subtract({w:n*s for w,n in t.items()})
            bound=sum(abs(n)*b4_dim(w) for w,n in d.items())
            assert bound>g
            witness=selected[0 if signs[2]<0 else 1]
            checks.append({"multiplicity_involution_signs_1_10_54":signs,
                           "necessary_even_gauge_dimension":bound,
                           "one_obstruction_type":witness,
                           "its_required_signed_gauge_multiplicity":d[witness]})
        ans[key]={"actual_even_gauge_rank":g,"raw_spin9_twined_character":show(r),
                  "sign_checks":checks,"minimum_bound_over_signs":min(z["necessary_even_gauge_dimension"] for z in checks)}
    assert ans["minimum"]["minimum_bound_over_signs"]==398929
    assert ans["older_repair"]["minimum_bound_over_signs"]==399270
    return {
        "schema":"11d-W65-constant-arrows-opposite-twining-obstruction-v1",
        "source_sha256":{key:sha(p) for key,p in (
            ("minimum",minimum),("previous",previous),("partial",partial),("kinetic",kinetic))},
        "quotient_twining_components_1_10_54":[show(t) for t in q],"by_raw_presentation":ans,
        "scope":"two sealed W65 Lorentz raw inventories with actual homogeneous gauges; exact fixed partial-height opposite fibres and old paired action; necessary normalizer condition, not all changed presentations"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("minimum","previous","partial","kinetic","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.minimum,a.previous,a.partial,a.kinetic)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
