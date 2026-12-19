#!/usr/bin/env python3
"""Exact Lorentz overlap bounds for the unresolved two-degree flat target."""

import argparse
from collections import Counter
from math import comb
from pathlib import Path

from count_frozen_Maxwell_top_packet import SPIN,VECTOR,ZERO,exterior,plus,tensor
from count_frozen_physical_anchor_packets import dimension,donor
from run_frozen_flat_top_leading import load,put,sh


def spin_exteriors(n):
    # Character dynamic program; do not enumerate actual exterior words.
    levels=[Counter() for _ in range(n+1)]
    levels[0][ZERO]=1
    for j,v in enumerate(SPIN,1):
        for h in range(min(n,j),0,-1):
            for w,x in levels[h-1].items():
                levels[h][plus(w,v)]+=x
    assert all(sum(c.values())==comb(32,h) for h,c in enumerate(levels))
    return levels


def run(base,out):
    path=lambda g:base/f'frozen-flat{g}-quadratic-target-20261120/classification.json'
    pure={}
    for g in (28,29):
        c=load(path(g))
        assert c['PBW_degree']==g and c['strict_quadratic_dimension'] in (182182,128128)
        pure[g]=Counter({tuple(x['highest_weight']):x['strict_multiplicity']
                         for x in c['decomposition'] if x['strict_multiplicity']})
    known=load(base/'frozen-flat27-quadratic-target-20261120/exact.json')
    assert known['strict_quadratic_dimension']==0 and known['checked_dominant_sectors']==35
    chars=spin_exteriors(12)
    v2,v3=exterior(VECTOR,2),exterior(VECTOR,3)
    data=[]
    for w in range(33,23,-1):
        g1,g2=w-2,w-4
        a=donor(tensor(v2,chars[32-g1]),0)
        b=donor(tensor(v3,chars[32-g2]),0)
        k=pure.get(g2,Counter())
        assert all(b.get(t,0)>=n for t,n in k.items())
        size1=sum(dimension(t)*n for t,n in a.items())
        size2=sum(dimension(t)*n for t,n in b.items())
        assert size1==55*comb(32,g1) and size2==165*comb(32,g2)
        cases=[]
        for t,n in sorted(a.items()):
            z=b.get(t,0)-k[t]
            h=min(n,z)
            cases.append(dict(weight=t,dimension=dimension(t),linear_donor_multiplicity=n,
                              tangent_quadratic_multiplicity=b.get(t,0),
                              homogeneous_quadratic_kernel_multiplicity=k[t],
                              allowed_linear_multiplicity_upper_bound=h))
        ub=sum(c['dimension']*c['allowed_linear_multiplicity_upper_bound'] for c in cases)
        data.append(dict(combined_weight=w,linear_PBW=g1,quadratic_PBW=g2,
                         linear_donor_dimension=size1,quadratic_donor_dimension=size2,
                         excluded_leading_dimension_lower_bound=size1-ub,
                         surviving_leading_dimension_upper_bound=ub,
                         excluded_irreps=[c['weight'] for c in cases if not c['allowed_linear_multiplicity_upper_bound']],
                         remaining_covariant_channel_count=sum(c['allowed_linear_multiplicity_upper_bound']*
                             (c['tangent_quadratic_multiplicity']-c['homogeneous_quadratic_kernel_multiplicity'])
                             for c in cases),cases=cases))
        print(w,size1,ub,len(data[-1]['excluded_irreps']),flush=True)
    put(out,dict(schema='11d-frozen-flat-mixed-momentum-leading-overlap-v1',
                 momentum_cutoff=2,no_operator_rank_claim=True,
                 prior_exact_pbw27_sha256=sh(base/'frozen-flat27-quadratic-target-20261120/exact.json'),
                 positive_homogeneous_classifications_sha256={g:sh(path(g)) for g in (28,29)},
                 grades=data))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('out',type=Path)
    run(**vars(p.parse_args()))
