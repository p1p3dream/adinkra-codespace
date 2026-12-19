#!/usr/bin/env python3
"""Highest-pair literal source slots that can produce the radical-volume A16."""

import argparse
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from stage_frozen_Maxwell_top_intertwiners import action_basis
from transport_frozen_Maxwell_receivers import digest


def run(fixture,prior,out):
    sw,vw,hw,*_=action_basis(json.loads(fixture.read_text()))
    q=np.load(prior/'stage.npz')
    B=q['B']
    assert not B[...,0].any()
    active=[j for j,v in enumerate(sw) if v[3]==1]
    rad=[j for j,v in enumerate(sw) if v[3]==-1]
    assert len(active)==len(rad)==16
    assert all(not B[j,:,1].any() for j in rad)
    assert all(B[j,:,1].any() for j in active)
    root=sum(1<<j for j in rad)
    Aface=list(combinations(range(11),3)).index((1,3,5))
    V=defaultdict(list)
    for j,w in enumerate(hw):
        V[w].append(j)
    cat=[]
    wire=[]
    for r,scalar in ((19,0),(17,0),(15,0),(13,0),(18,1),(16,1),(14,1)):
        deg=((32 if scalar else 31)-r)//2
        # Graded source characteristic of the highest C, with momentum
        # tensor specialized to the fixed opposite isotropic vector.
        target=(2,2,2,2-2*deg,0)
        # Exactly q active Weyl slots are removed by Clifford contraction.
        seen=set()
        for order in ((2,0) if scalar else (3,1)):
            num=r+order-16
            if num<0 or num%2 or num//2>order:
                continue
            q=num//2
            assert 16-r+q==order-q
            for acts in combinations(active,q):
                for gone in combinations(rad,16-r+q):
                    w=root^sum(1<<q for q in gone)
                    w|=sum(1<<q for q in acts)
                    S=tuple(sum(sw[j][k] for j in acts)-sum(sw[j][k] for j in gone)
                            +(0 if k!=3 else -16) for k in range(5))
                    diff=tuple(a-b for a,b in zip(target,S,strict=True))
                    if scalar:
                        if diff!=(0,)*5: continue
                        cols=(0,)
                    else:
                        cols=V.get(diff,())
                    for j in cols:
                        seen.add((w,j,scalar))
        seen=sorted(seen)
        cut=len(wire)
        wire+=seen
        cat.append(dict(source_exterior_degree=r,scalar=bool(scalar),momentum_polynomial_degree=deg,
                        pointwise_slots=len(seen),range=[cut,len(wire)]))
    out.mkdir(parents=True,exist_ok=True)
    np.array(wire,dtype='<u4').tofile(out/'source-keys.u32')
    np.array([root],dtype='<u4').tofile(out/'A3-words.u32')
    B[...,1].astype('<i4').tofile(out/'B-imag.i32')
    x=dict(schema='11d-Maxwell-bottom-endpoint-open-chart-source-weights-v1',A3_Cartan_form_row=Aface,
           bottom_PBW_word_mask=root,fixture_sha256=digest(fixture),prior_stage=digest(prior/'manifest.json'),
           cases=cat,scope=('These are source weight slots at the open pair, before enforcing extension '
                            'to a globally polynomial covariant; nonzero means only pointwise availability.'))
    (out/'endpoint.json').write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')
    print([z['pointwise_slots'] for z in cat],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('fixture','prior','out'):
        p.add_argument(a,type=Path)
    z=p.parse_args()
    run(z.fixture,z.prior,z.out)
