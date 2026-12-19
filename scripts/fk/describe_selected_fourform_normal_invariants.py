#!/usr/bin/env python3
"""Exact Spin(9)-invariant dimensions for the finite physical normal line."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from pathlib import Path

Z=(0,)*4
RHO=(7,5,3,1)


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def count_tensor(A,B):
    c=Counter()
    for a,n in A.items():
        for b,m in B.items():c[add(a,b)]+=n*m
    return c


def wt(W):
    return tuple(map(sum,zip(*W,strict=True))) if W else Z


def exterior(a,k,n=4):
    zero=(0,)*n
    return Counter(tuple(map(sum,zip(*b,strict=True))) if b else zero for b in combinations(a,k))


def encode_hash(d):
    return sha256(json.dumps(sorted(d.items()),separators=(',',':')).encode()).hexdigest()


def make():
    weights=[Z,*[tuple(s*2*int(j==a) for j in range(4)) for a in range(4) for s in (-1,1)]]
    spin=list(product((-1,1),repeat=4))
    V=Counter(weights);S=Counter(spin)
    H=(Counter(wt(x) for x in combinations_with_replacement(weights,2))-Counter({Z:1})
       +exterior(weights,3)+count_tensor(V,S)-S)
    assert H.total()==256
    X={r:exterior(spin,r) for r in range(17)}
    den=[]
    for p in permutations(range(4)):
        sign0=(-1)**sum(p[j]>p[k] for j,k in combinations(range(4),2))
        for s in product((-1,1),repeat=4):
            lam=tuple(x-y for x,y in zip(RHO,(s[j]*RHO[p[j]] for j in range(4)),strict=True))
            den.append((lam,sign0*(-1)**s.count(-1)))
    assert len({lam for lam,z in den})==384
    def invariants(A,B):
        t=0
        for mu,eps in den:
            t+=eps*sum(n*B[tuple(x-y for x,y in zip(mu,w,strict=True))] for w,n in A.items())
        assert t>=0
        return t
    src3=count_tensor(exterior(weights,3),H)
    src2=count_tensor(exterior(weights,2),H)
    # Spinor S0 output has boost +/-1, one copy of S each.
    bigV=[(0,*w) for w in weights]+[(2,*Z),(-2,*Z)]
    bigS=Counter((b,*w) for b in (-1,1) for w in spin)
    wt4=count_tensor(exterior(bigV,4,5),bigS)-count_tensor(exterior(bigV,3,5),bigS)
    assert wt4.total()==5280
    y4={}
    for (b,*w),n in wt4.items():
        y4.setdefault(b,Counter())[tuple(w)]=n
    y1=count_tensor(S,H)
    y4={k:count_tensor(v,H) for k,v in y4.items()}
    rows=[]
    for j in range(10):
        t,n=16-2*j,17-2*j
        z=35-4*j
        A3=invariants(src3,X[t]) if t in X else 0
        A2=invariants(src2,X[n]) if n in X else 0
        V0=sum(invariants(y1,X[(z-h)//2]) for h in (-1,1) if (z-h)//2 in X)
        V4=sum(invariants(g,X[(z-h)//2]) for h,g in y4.items() if (z-h)//2 in X)
        rows.append(dict(normal_degree=j,transverse_radical_degree=t,
            longitudinal_radical_degree=n,unknown_transverse=A3,unknown_longitudinal=A2,
            S0_rows=V0,S4_rows=V4))
    assert (rows[0]['unknown_transverse'],rows[0]['unknown_longitudinal'])==(1,0)
    assert (rows[1]['unknown_transverse'],rows[1]['unknown_longitudinal'])==(3,1)
    return dict(schema='11d-finite-normal-invariant-character-v1',weights_doubled=True,
                rows=rows,active_character_sha256=encode_hash(H),radical_exterior_characters_sha256={
                    k:encode_hash(v) for k,v in X.items()},S4_external_boost_character_sha256=encode_hash(wt4))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('out',type=Path);x=a.parse_args()
    d=make();x.out.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    for r in d['rows']:print(r)
