#!/usr/bin/env python3
"""Check the complete Weyl-character identity of a finite-field rank deficit."""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
from itertools import combinations,permutations,product
import json
from math import prod
from pathlib import Path

from check_frozen_g27_cartan_rank_dimensions import orbit,plus

RHO=(7,5,3,1)
DENOM=list((v,s,(-1)**sum(v[i]>v[j] for i,j in combinations(range(4),2))*prod(s))
           for v in permutations(range(4)) for s in product((-1,1),repeat=4))


def action(w,v,s):
    return tuple(w[i]*x for i,x in zip(v,s,strict=True))


def dimension(w):
    h=plus(w,RHO)
    x=prod(Fraction(h[i],RHO[i]) for i in range(4))
    x*=prod(Fraction(h[i]**2-h[j]**2,RHO[i]**2-RHO[j]**2) for i,j in combinations(range(4),2))
    assert x.denominator==1
    return x.numerator


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','output'):p.add_argument(name,type=Path)
    a=p.parse_args()
    raw=a.source.read_bytes()
    d=json.loads(raw)
    chi={tuple(z['doubled_weight']):z['target_rows']-z['rank_lower_bound'] for z in d['blocks']}
    spaces={u:m for w,m in chi.items() if m for u in orbit(w)}
    assert all(m>0 for m in spaces.values())
    l=Counter()
    for w,m in spaces.items():
        for v,s,sign in DENOM:l[plus(w,action(RHO,v,s))]+=sign*m
    terms=[];r=Counter()
    for w,m in chi.items():
        h=plus(w,RHO);q=l[h]
        if q==0:continue
        assert q>0 and m
        for v,s,sign in DENOM:r[action(h,v,s)]+=q*sign
        terms.append({'doubled_highest_weight':w,'copies':q,'Weyl_dimension':dimension(w)})
    assert l==r
    total=sum(x['copies']*x['Weyl_dimension'] for x in terms)
    assert total==sum(spaces.values())==d['rank_ceiling']-d['rank_lower_bound']
    out={'schema':'11d-frozen-grade27-H3-modular-deficit-character-v1',
         'source_sha256':hashlib.sha256(raw).hexdigest(),'prime':d['prime'],
         'weight_space_deficit':total,'dominant_weights_checked':len(chi),
         'complete_Weyl_alternant_equality_verified':True,'formal_cokernel_character':terms,
         'scope':'Exact formal Weyl character of the finite-field deficit relative to the listed ceiling, not a characteristic-zero upper bound or a module splitting.'}
    a.output.write_text(json.dumps(out,indent=2)+'\n')
    print(total,len(terms))


if __name__=='__main__':
    main()
