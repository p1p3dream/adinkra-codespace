#!/usr/bin/env python3
"""Verify the active Fock Cartan basis and size the exact grade-27 solve."""
import argparse
from collections import Counter
from itertools import combinations,combinations_with_replacement,permutations,product
import json
from pathlib import Path

from check_frozen_flat_a3_injectivity import PIN,signed_comp
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha

ZERO=(0,)*4
V=[tuple(2*s if j==k else 0 for j in range(4)) for k in range(4) for s in (-1,1)]+[ZERO]
S=list(product((-1,1),repeat=4))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def nsum(w):
    return tuple(map(sum,zip(*w))) if w else ZERO


def prodchar(a,b):
    out=Counter()
    for x,m in a.items():
        for y,n in b.items():
            out[plus(x,y)]+=m*n
    return +out


def exterior(a,k):
    return Counter(nsum(b) for b in combinations(a,k))


def symmetric(a,k):
    return Counter(nsum(b) for b in combinations_with_replacement(a,k))


def actual_fock(cl):
    g=cl['gamma_columns']
    transport=cl['C_inverse_columns'][:16]
    inverse={s:(d,c) for d,(s,c) in enumerate(transport)}
    assert set(inverse)==set(range(16,32))
    modes=[]
    for a in range(2,10,2):
        G=signed_comp(g[a],g[a+1])
        q={}
        for r,(s,c) in enumerate(transport):
            t,k=G[s]
            j,z=inverse[t]
            assert r^j==1
            q[j,r]=z*c*k
        for (a,b),x in q.items():
            assert q[b,a]==-x
        modes.append(q)
    weights=[[] for _ in range(256)]
    for D in modes:
        for m in range(256):
            z=0
            for (j,k),c in D.items():
                out=m^(1<<(k//2))^(1<<(j//2))
                assert out==m
                m1,v=derivative(j,out)
                m0,w=derivative(k,m1)
                assert m0==m
                x,y=mul(v,w)
                assert x==0 and abs(y)==1
                z+=c*y
            # J = q^T Gamma_a Gamma_b q / 8. Keep double weights.
            assert z%4==0
            weights[m].append(z//4)
    ev=Counter(tuple(q) for m,q in enumerate(weights) if m.bit_count()%2==0)
    odd=Counter(tuple(q) for m,q in enumerate(weights) if m.bit_count()%2==1)
    b44=symmetric(V,2)-Counter({ZERO:1})
    b84=exterior(V,3)
    f128=prodchar(Counter(V),Counter(S))-Counter(S)
    assert [sum(q.values()) for q in (b44,b84,f128)]==[44,84,128]
    assert ev==b44+b84 and odd==f128
    return {i:tuple(w) for i,w in enumerate(weights)}


def orbit(w):
    return {tuple(z*s for z,s in zip(u,v,strict=True)) for u in set(permutations(w))
            for v in product((-1,1),repeat=4)}


def top_tables(fock,archive):
    assert sum(fock.values())==256
    D=next(q for q in archive['degrees'] if q['exterior_degree']==14)
    assert D['rank_exact']
    image={}
    for q in D['dominant_blocks']:
        assert q['ranks'][0]==q['ranks'][1]
        O=orbit(q['Cartan_weight_doubled'])
        assert len(O)==q['Weyl_orbit']
        for u in O:
            assert u not in image
            image[u]=q['ranks'][0]
    assert sum(image.values())==2175
    # At grade 27, the H+3 source has radical degree 12. The radical
    # spin character is self-dual, so fourth complements have the
    # same weights. At T,b degree 15 there is one such complement.
    A=prodchar(exterior(V,3)+Counter(V),Counter(S))
    assert A.total()==1488
    # The exact 16-dimensional H+3 deficit must be the spinor:
    # all weights in these packets are half-integral, and the least
    # half-integral irreducible Spin(9) highest weight has dimension16.
    assert all(all(x%2 for x in w) for w in A)
    A=A-Counter(S)
    assert A.total()==1472
    source=prodchar(prodchar(Counter(S),exterior(S,4)),fock)
    goal=prodchar(A+Counter(image),fock)
    assert source.total()==7454720 and goal.total()==3647*256
    dominant=[]
    for w in sorted(goal):
        if w[0]>=w[1]>=w[2]>=w[3]>=0:
            r,c=goal[w],source[w]
            orb=orbit(w)
            assert all(goal[u]==r and source[u]==c for u in orb)
            dominant.append({"doubled_weight":w,"target_rows":r,"source_columns":c,"orbit":len(orb),
                             "dense_elements":r*c})
    assert sum(q['target_rows']*q['orbit'] for q in dominant)==goal.total()
    return dominant


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    hf=a.results/'physical-dual-typed-first-local-gauge-20261119'
    nc=mt/'null-clifford-section-complete-fixture.json'
    gt=a.results/'physical-fk-unchanged-descendant-prolongation-20261119'/'global-translation-20261119.json'
    rc=hf/'frozen-flat-A3-null-cartan-exact.json'
    cl=json.loads(nc.read_bytes())
    raw=gt.read_bytes();assert sha(gt)==PIN
    assert json.loads(raw)['gamma_columns']==cl['gamma_columns']
    W=actual_fock(cl)
    C=top_tables(Counter(W.values()),json.loads(rc.read_bytes()))
    obj={'schema':'11d-frozen-grade27-exact-Cartan-preflight-v1',
         'inputs':{'clifford_sha256':sha(nc),'translation_sha256':sha(gt),'delta_14_Cartan_sha256':sha(rc)},
         'Fock_doubled_Cartan_weights':W,
         'Fock_characters_match_even_44_plus_84_odd_128':True,
         'independent_Weyl_blocks':len(C),
         'actual_source_dimension':7454720,'conditioned_target_rank_ceiling':3647*256,
         'largest_dense_block':max(C,key=lambda t:t['dense_elements']),
         'all_dominant_dense_elements':sum(x['dense_elements'] for x in C),
         'dominant_weight_counts':C,
         'scope':'Exact block dimensions, not actual operator ranks. Only H+3, metric automatically flat.'}
    a.output.write_text(json.dumps(obj,indent=2)+'\n')
    print({k:v for k,v in obj.items() if k not in ('Fock_doubled_Cartan_weights','dominant_weight_counts')})


if __name__=='__main__':
    main()
