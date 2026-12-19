#!/usr/bin/env python3
"""Geometric Spin(10) multiplicity candidates for the pinned wave lift."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json

# The 84 is Lambda^3(vector 9), not Lambda^2(vector 9).
B4_WAVE=((4,0,0,0),(2,2,2,0),(3,1,1,1))
B4_NAMES=('44','84','128')
RHO_D=(8,6,4,2,0)
RHO_B=(7,5,3,1)

def add(*vecs):
    return tuple(map(sum,zip(*vecs)))

def tensor(a,b):
    z=Counter()
    for u,x in a.items():
        for v,y in b.items():
            z[add(u,v)]+=x*y
    return z

def par(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

@lru_cache(None)
def weyl(rho,D):
    n=len(rho)
    z=Counter()
    for p in permutations(range(n)):
        for h in product((-1,1),repeat=n):
            sign=prod(h)
            if D and sign<0:
                continue
            shift=tuple(rho[i]-h[i]*rho[p[i]] for i in range(n))
            z[shift]+=par(p)*(1 if D else sign)
    return tuple((w,c) for w,c in z.items() if c)

def highest(a,D):
    rho=RHO_D if D else RHO_B
    out={}
    for w,n in a.items():
        if not n or not w[0]>=w[1]>=w[2]>=w[3]:
            continue
        if D and w[3]<abs(w[4]) or not D and w[3]<0:
            continue
        n=sum(c*a.get(add(w,t),0) for t,c in weyl(rho,D))
        assert n>=0
        if n:
            out[w]=n
    return out

def dim(w,D):
    rho=RHO_D if D else RHO_B
    x=add(w,rho)
    ans=prod(F(x[i]**2-x[j]**2,rho[i]**2-rho[j]**2)
             for i,j in combinations(range(len(rho)),2))
    if not D:
        ans*=prod(F(a,b) for a,b in zip(x,rho))
    assert ans.denominator==1
    return int(ans)

def eligible(w,b):
    lower=(*w[1:4],abs(w[-1]))
    return all(lo<=z<=hi and not (z-lo)%2 for lo,z,hi in zip(lower,b,w[:4]))

def casimir(w):
    # Four times the quadratic Casimir in long-root norm 2.
    return sum(a*(a+2*b) for a,b in zip(w,RHO_D))

def keyclass(w):
    # Even power sums of the Harish-Chandra shifted coordinates.
    x=add(w,RHO_D)
    return tuple(sum(a**(2*j) for a in x) for j in range(1,6))

def fock(weights,center):
    zero=(0,)*len(weights[0])
    assert add(*weights)==zero if center else True
    out=[Counter(),Counter()]
    for parity in range(2):
        for k in range(parity,len(weights)+1,2):
            for t in combinations(weights,k):
                v=add(*t) if t else zero
                out[parity][v]+=1
    return out

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    spin=list(product((-1,1),repeat=5))
    vec=[tuple(2*b*(i==j) for i in range(5)) for j in range(5) for b in (-1,1)]
    dd=Counter(add(x,y) for x,y in combinations(vec,2))
    dd.subtract(vec)
    # tensor the virtual Weyl expression by the spin character before
    # asserting coefficient nonnegativity.
    F0=tensor(dd,Counter(spin))
    assert sum(F0.values())==1120 and min(F0.values())>=0
    assert highest(F0,True)=={(3,3,1,1,-1):1,(3,3,1,1,1):1}
    hs=[w for w in spin if prod(w)==1]
    right=fock(hs,True)

    # Verify the radical Fock character with its centered B4 weights.
    sp9=list(product((-1,1),repeat=4))
    pos=[w for w in sp9 if w[0]==1]
    off=tuple(-sum(w[i] for w in pos)//2 for i in range(4))
    rb4=Counter()
    for u in fock(pos,False):
        for k,c in u.items():
            rb4[add(k,off)]+=c
    assert highest(rb4,False)=={w:1 for w in B4_WAVE}
    assert [dim(w,False) for w in B4_WAVE]==[44,84,128]

    result=[]
    union={}
    for e,H in enumerate(right):
        assert sum(H.values())==32768
        pooled=tensor(F0,H)
        v=highest(pooled,True)
        assert sum(m*dim(w,True) for w,m in v.items())==1120*32768
        for w in v:
            lo=(*w[1:4],abs(w[4]))
            # Check the interlacing normalization by its full branching dimension.
            bb=product(*(range(l,u+1,2) for l,u in zip(lo,w[:4])))
            assert sum(dim(b,False) for b in bb)==dim(w,True)
        sel={w:c for w,c in v.items() if any(eligible(w,b) for b in B4_WAVE)}
        for w in v:
            union[w]=w in sel
        res=[]
        for w,c in sorted(v.items()):
            res.append(dict(doubled_highest=w,dim=dim(w,True),multiplicity_upper=c,
                            four_times_casimir=casimir(w),wave_restrictions=[
                                name for b,name in zip(B4_WAVE,B4_NAMES) if eligible(w,b)]))
        result.append(dict(fock_parity=e,possible_isotypes=len(v),wave_eligible_isotypes=len(sel),
                           pruned_multiplicity_mass=sum(m*dim(w,True) for w,m in v.items() if w not in sel),
                           isotypes=res))
    vals=lambda flag:{casimir(w) for w,f in union.items() if f==flag}
    inc,exc=vals(True),vals(False)
    shifts={keyclass(w):[] for w in union}
    for w,f in union.items():
        shifts[keyclass(w)].append(f)
    assert all(len(set(v))==1 for v in shifts.values())
    pair_bins={}
    for w,f in union.items():
        pair_bins.setdefault(keyclass(w)[:2],set()).add(f)
    assert all(len(v)==1 for v in pair_bins.values())
    for slope in range(1000):
        ii={p[1]+slope*p[0] for p,v in pair_bins.items() if True in v}
        oo={p[1]+slope*p[0] for p,v in pair_bins.items() if False in v}
        if not ii&oo:
            break
    else:
        raise AssertionError('no bounded central slope')
    d=dict(schema='p05-cartan-plus-generic-wave-isotype-filter-v1',
           geometric_character_bound_not_a_gauge_decomposition=True,
           parity_label_of_pinned_plus_not_assumed=True,
           doubled_radical_fock_types_and_dimensions=list(zip(B4_WAVE,B4_NAMES)),
           parity_packets=result,union_possible=len(union),union_eligible=sum(union.values()),
           casimir_collisions=sorted(inc&exc),
           quadratic_casimir_values_eligible=sorted(inc),
           quadratic_casimir_values_excluded=sorted(exc),
           even_power_sums_separate_filter=True,
           shifted_quadratic_quartic_joint_bins=len(pair_bins),
           quartic_plus_slope_times_quadratic=slope,
           separating_central_values_eligible=sorted(ii),
           separating_central_values_excluded=sorted(oo),
           characteristic_zero_lagrange_projector_degree_bound=len(ii|oo)-1,
           further_projection_not_evaluated_on_saved_wave=True)
    a.out.write_text(json.dumps(d,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    main()
