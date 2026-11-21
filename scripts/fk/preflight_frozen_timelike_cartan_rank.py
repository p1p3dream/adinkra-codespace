#!/usr/bin/env python3
"""Exact Cartan capacities and streamed literal rank plan for the timelike image."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,permutations,product
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha
from verify_frozen_timelike_metric_rank import RHO,plus


def neg(w):
    return tuple(-k for k in w)


def simple_coordinates(x):
    a,b,c,d,e=x
    q=(a,b+a,c+b+a)
    z=a+b+c+d
    if any(k%2 for k in q) or (z-e)%4 or (z+e)%4:
        return None
    r=(*(k//2 for k in q),(z-e)//4,(z+e)//4)
    return r if min(r)>=0 else None


def signed_orbit(w):
    out=Counter()
    for q in permutations(range(5)):
        sign=(-1)**sum(q[i]>q[j] for i,j in combinations(range(5),2))
        for s in product((-1,1),repeat=5):
            if s.count(-1)%2==0:
                out[tuple(s[i]*w[q[i]] for i in range(5))]+=sign
    assert len(out)==1920 and all(v in (-1,1) for v in out.values())
    return out


ROOTS=tuple(sorted(simple_coordinates(tuple(2*int(k==i)+2*s*int(k==j) for k in range(5)))
                   for i,j in combinations(range(5),2) for s in (-1,1)))


@lru_cache(None)
def partition(x,i=0):
    if not any(x):return 1
    if i==len(ROOTS):return 0
    r=ROOTS[i]
    y=plus(x,neg(r))
    return partition(x,i+1)+(partition(y,i) if min(y)>=0 else 0)


def mult(highest,w):
    if simple_coordinates(plus(highest,neg(w))) is None:
        return 0
    out=0
    for v,c in orbit_plus_rho(highest).items():
        x=simple_coordinates(plus(v,neg(plus(w,RHO))))
        if x is not None:
            out+=c*partition(x)
    assert out>=0
    return out


@lru_cache(None)
def orbit_plus_rho(w):
    return signed_orbit(plus(w,RHO))


def twist(A,B):
    r=Counter()
    for u,x in A.items():
        for v,y in B.items():r[plus(u,v)]+=x*y
    return r


def ext(W,k):
    return Counter(tuple(map(sum,zip(*xs,strict=True))) for xs in combinations(W,k))


def sym(W,k):
    return Counter(tuple(map(sum,zip(*xs,strict=True))) for xs in combinations_with_replacement(W,k))


def build(a3):
    zero=(0,)*5
    v=[tuple(2*s*int(i==j) for i in range(5)) for j in range(5) for s in (-1,1)]
    fock=Counter({zero:1})
    S=tuple(product((-1,1),repeat=5))
    for x in S:
        if x.count(-1)%2==0:
            fock=fock+Counter({plus(w,x):m for w,m in fock.items()})
    assert fock.total()==2**16
    met=twist(fock,sym(v,2))
    a=twist(fock,ext(v,2)+ext(v,3))
    cols=twist(fock,twist(Counter(v),Counter(S)))+fock
    gauge=twist(fock,Counter([zero,*v]))
    metric_missing=sym(v,6)-sym(v,4)
    assert metric_missing.total()==4290
    deficits={tuple(q['highest_weight_doubled']):q['A3_target_multiplicity']-q['A3_image_upper_multiplicity']
              for z in a3['chiralities'][1]['parities'] for q in z['matter_sectors']
              if q['A3_target_multiplicity']>q['A3_image_upper_multiplicity']}
    assert len(deficits)==11
    out={}
    for w in sorted(met.keys()|a.keys()):
        if not w[0]>=w[1]>=w[2]>=w[3]>=abs(w[4]):continue
        deficit=sum(m*mult(h,w) for h,m in deficits.items()) if w[0]%2==0 else 0
        r=met[w]-metric_missing[w]
        s=a[w]-deficit
        assert r+s<=cols[w]-gauge[w] and min(r,s)>=0
        out[w]={'doubled_weight':w,'columns':cols[w],'rows':met[w]+a[w],'metric_rows':met[w],
                'scale_columns':fock[w],
                'matter_rows':a[w],'known_vector_gauge_rank':gauge[w],'exact_metric_rank':r,
                'conditioned_matter_rank_upper_bound':s,'joint_rank_upper_bound':r+s}
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('capacity',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--small-cells',type=int,default=8000)
    a=p.parse_args()
    q=json.loads(a.capacity.read_bytes())
    plan=build(q)
    blocks=list(plan.values())
    marked=[x for x in blocks if x['rows']*x['columns']<=a.small_cells]
    marked.sort(key=lambda x:(x['rows']*x['columns'],x['doubled_weight']))
    out={'schema':'11d-frozen-timelike-literal-Cartan-rank-plan-v1',
         'conditioned_capacity_sha256':sha(a.capacity),'blocks':blocks,
         'suggested_smaller_stage_weights':[x['doubled_weight'] for x in marked]}
    publish(a.output,out)
    print(len(plan),len(marked),max(x['rows']*x['columns'] for x in marked),
          sum(x['columns'] for x in marked),flush=True)


if __name__=='__main__':
    main()
