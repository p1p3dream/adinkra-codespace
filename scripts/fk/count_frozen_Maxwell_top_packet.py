#!/usr/bin/env python3
"""Weyl-alternant count for the exhaustive Maxwell top-band input space."""

import argparse
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import comb, prod
from pathlib import Path


ZERO = (0,)*5
SPIN = tuple(product((-1, 1), repeat=5))
VECTOR = (ZERO,) + tuple(tuple(d if k == j else 0 for k in range(5))
                        for d in (-2, 2) for j in range(5))
WEYL_GENERATOR = (2, 2, 2, 2, 0)  # Lambda^4 V, doubled Carts.
RHO = (9, 7, 5, 3, 1)


def plus(a, b):
    return tuple(x+y for x, y in zip(a,b,strict=True))


def exterior(weights, n):
    return Counter(tuple(map(sum, zip(*w, strict=True))) if n else ZERO
                   for w in combinations(weights,n))


def tensor(a,b):
    c=Counter()
    for i,x in a.items():
        for j,y in b.items():
            c[plus(i,j)] += x*y
    return c


def multiplicity(chars, highest):
    total=0
    top=plus(highest,RHO)
    for perm in permutations(range(5)):
        sign=(-1)**sum(perm[a]>perm[b] for a,b in combinations(range(5),2))
        for q in product((-1,1),repeat=5):
            key=tuple(top[j]-q[j]*RHO[perm[j]] for j in range(5))
            total+=sign*prod(q)*chars[key]
    return total


def main(out, next_band=False):
    v, s = Counter(VECTOR), Counter(SPIN)
    h=tensor(v,s)-s
    assert sum(h.values())==320
    assert multiplicity(h,(3,1,1,1,1))==multiplicity(v,(2,0,0,0,0))==1
    assert multiplicity(exterior(VECTOR,4),WEYL_GENERATOR)==1
    rows=[]
    slots=(('H',31,0),('H',29,1),('scale',32,0),('scale',30,1))
    if next_band:
        slots+=(('H',27,2),('scale',28,2))
    sym2=Counter(plus(a,b) for a,b in combinations_with_replacement(VECTOR,2))
    sym2[ZERO]-=1   # exact shell: mod out the invariant q
    for carrier,r,d in slots:
        # Spin exterior volume is trivial, so Lambda^r S = Lambda^(32-r) S.
        c=exterior(SPIN,32-r)
        if carrier=='H':
            c=tensor(c,h)
        if d==1:
            c=tensor(c,v)
        elif d==2:
            c=tensor(c,sym2)
        dimension=comb(32,r)*(320 if carrier=='H' else 1)*{0:1,1:11,2:65}[d]
        assert sum(c.values())==dimension
        rows.append(dict(carrier=carrier,PBW_exterior_degree=r,momentum_degree=d,
                         full_dimension=dimension,
                         weight_support=len(c),
                         equivariant_Maxwell_input_dimension=multiplicity(c,WEYL_GENERATOR)))
    out.write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-top-packet-Weyl-inventory-v1',
        generator_highest_weight_doubled=WEYL_GENERATOR,
        literal_source_slots=rows,
        equivariant_input_dimension=sum(r['equivariant_Maxwell_input_dimension'] for r in rows),
        scope=(('Dimension of the covariant input truncation for G exterior 30 and 32, '
                'Rarita exterior 31, and Riemann exterior 28, 30 and 32. '
                'No operator rank is claimed.') if next_band else (
                'Dimension of the covariant input truncation for G exterior 32 '
                'and Riemann exterior 30 and 32. No operator rank is claimed.'))),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--next-band',action='store_true')
    a=p.parse_args()
    main(a.output,a.next_band)
