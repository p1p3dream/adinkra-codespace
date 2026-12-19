#!/usr/bin/env python3
"""Complete the two degree-nine frame maps at the bottom Maxwell exterior slot."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from math import gcd,lcm
import json
from pathlib import Path

import numpy as np

from count_frozen_physical_anchor_packets import minus
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_anchor_relations import exact_actions,step
from stage_frozen_Maxwell_weighted_rows import halves
from solve_frozen_physical_anchor_scale import slots
from verify_frozen_Maxwell_B5_endpoint_coefficients import sh


def run(fixture,inventory,endpoint,out):
    J=json.loads(inventory.read_text())
    P=J['packets'][0]['carriers'][0]
    C=next(q for q in P['grades'] if q['momentum_degree']==9)
    assert C['exterior_degree']==13 and C['hom_dimension']==2 and C['open_pair_coordinates']==56
    frame,root=exact_actions(json.loads(fixture.read_bytes()))
    sw,_,hw,*_=frame
    ht=halves(sw,13)
    w=(2,2,2,-16,0)
    K=[]
    for h,a in enumerate(hw):
        q=minus(w,a)
        if max(map(abs,q))<=13:
            K.extend((m,h) for m in slots(ht,13,q))
    K=sorted(K)
    M=json.loads((endpoint/'endpoint.json').read_text())
    ep=next(a for a in M['cases'] if a['source_exterior_degree']==13 and not a['scalar'])
    a,b=ep['range']
    r=np.fromfile(endpoint/'source-keys.u32',dtype='<u4').reshape(-1,3)[a:b]
    assert np.array_equal(np.array(K,dtype=np.uint32),r[:,:2])
    rows=[]
    profile=[]
    for j,(_,e,f) in enumerate(root):
        p=defaultdict(dict)
        for k,kl in enumerate(K):
            for u,z in step({kl:1},f if j==0 else e,False).items():
                p[u][k]=Q(z)
        rows.extend(p[u] for u in sorted(p))
        profile.append(len(p))
    rk,free,coeff=sparse_eliminate(rows,len(K))
    assert rk==54 and len(free)==2
    V=[]
    for k in free:
        col=[Q(x.get(k,0)) for x in coeff]
        den=lcm(*(x.denominator for x in col))
        I=[int(x*den) for x in col]
        g=gcd(*I)
        V.append([i//g for i in I])
    for r0 in rows:
        assert all(sum(z*v[k] for k,z in r0.items())==0 for v in V)
    info=dict(schema='11d-frozen-Maxwell-H13-complete-covariant-frame-v1',
              source_grade=13,momentum_degree=9,complete_anchor_basis=V,frame_coordinate_range=[a,b],
              frame_coordinate_sha256=sh(endpoint/'source-keys.u32'),independent_root_rank=rk,root_rows=profile,
              exact_substitutions=len(rows)*len(V),inventory_sha256=sh(inventory))
    out.write_text(json.dumps(info,indent=2,sort_keys=True)+'\n')
    print('complete H13 basis',rk,[sum(bool(i) for i in v) for v in V],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','inventory','endpoint','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fixture,a.inventory,a.endpoint,a.out)
