#!/usr/bin/env python3
"""Complete selected Maxwell frame grades by the five direct anchor roots."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from math import gcd,lcm
from pathlib import Path
import struct

import numpy as np

from count_frozen_physical_anchor_packets import minus
from frozen_Maxwell_signed_limbs import encode_signed
from solve_frozen_physical_anchor_scale import slots
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_anchor_relations import exact_actions,step
from stage_frozen_Maxwell_weighted_rows import halves
from transport_frozen_Maxwell_receivers import digest


def run(fixture,inventory,path,grade,stage_only=False,packet='matter',sector='Maxwell'):
    path.mkdir(parents=True,exist_ok=True)
    seq=json.loads(inventory.read_text())['packets']
    meta=next(x for x in seq if (x['sector'],x['packet'])==(sector,packet))
    J=next(x for x in meta['carriers'] if x['field']=='frame')
    C=next(q for q in J['grades'] if q['exterior_degree']==grade)
    n,k=C['open_pair_coordinates'],C['hom_dimension']
    assert n and k
    d=C['momentum_degree']
    F,A=exact_actions(json.loads(fixture.read_bytes()))
    sw,_,hw,*_=F
    ht=halves(sw,min(grade,32-grade))
    u=C['anchor_weight']
    w=tuple(u[j] for j in (3,1,2,0,4))
    K=[]
    cache={}
    for h,a in enumerate(hw):
        q=minus(w,a)
        if max(map(abs,q))>min(grade,32-grade):
            continue
        if q not in cache:
            cache[q]=slots(ht,grade,q)
        K.extend((m,h) for m in cache[q])
    assert len(K)==n
    K.sort()
    assert len(set(K))==len(K)
    rows=[]
    profile=[]
    for j,(_,e,f) in enumerate(A):
        p=defaultdict(dict)
        for k0,kl in enumerate(K):
            for u,z in step({kl:1},f if j==0 else e,False).items():
                p[u][k0]=Q(z)
        rows.extend(p[u] for u in sorted(p))
        profile.append(len(p))
    m=len(rows)
    name=f'H{grade}'
    f=path/(name+'.coo')
    data=np.array(sorted(((j*m+i)<<16)|(int(c)%257) for i,r in enumerate(rows) for j,c in r.items()
                         if int(c)%257),dtype='<u8')
    with f.open('wb') as q:
        q.write(struct.pack('<8sQ', b'FKRCOO01',len(data)));data.tofile(q)
    shape=dict(rows=m,columns=n,expected_nullity=k,nonzero=len(data),coo_sha256=digest(f))
    (path/(name+'-stage.json')).write_text(json.dumps(shape,indent=2)+'\n')
    print(name,'staged',m,n,len(data),flush=True)
    if stage_only:
        return
    rk,free,coeff=sparse_eliminate(rows,len(K))
    assert rk==n-k and len(free)==k
    # Row data are integral. The vectorized substitution path uses a
    # verified signed bound and an arbitrary-integer fallback per column.
    index=np.asarray([(i,j,int(c)) for i,r in enumerate(rows) for j,c in r.items()],dtype=np.int64).reshape(-1,3)
    R,S,F0=index.T
    norm=np.zeros(m,dtype=np.int64);np.add.at(norm,R,np.abs(F0))
    norm=int(norm.max(initial=0))
    V=[]
    for j in free:
        col=[a.get(j,0) for a in coeff]
        den=lcm(*(Q(x).denominator for x in col))
        vv=[int(x*den) for x in col]
        g=gcd(*vv)
        vv=[v//g for v in vv]
        peak=max(map(abs,vv))
        if norm*peak<2**62:
            y=np.zeros(m,dtype=np.int64)
            a=np.asarray(vv,dtype=np.int64)
            np.add.at(y,R,F0*a[S])
            assert not y.any()
        else:
            assert all(sum(c*vv[b] for b,c in a.items())==0 for a in rows)
        V.append(vv)
    U=np.asarray(V,dtype=object).T
    q=path/(name+'-exact-frame.npz')
    np.savez_compressed(q,coordinates=np.c_[np.asarray(K,dtype=np.uint32),np.zeros(n,dtype=np.uint32)],
                        **encode_signed(U.flat,U.shape))
    s=dict(schema=('11d-frozen-Maxwell-direct-complete-anchor-frame-v1' if sector=='Maxwell' else
                   '11d-frozen-physical-direct-complete-anchor-frame-v1'),rank=rk,nullity=k,
           momentum_degree=d,frame_exterior_degree=grade,integer_substitutions=m*k,packet=packet,
           sector=sector,literal_anchor_weight=w,
           complete_frame_sha256=digest(q),inventory_sha256=digest(inventory),stage=shape,root_rows=profile)
    (path/(name+'-frame.json')).write_text(json.dumps(s,indent=2,sort_keys=True)+'\n')
    print(name,'complete exact frame',rk,k,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','inventory','staging'):p.add_argument(k,type=Path)
    p.add_argument('grade',type=int)
    p.add_argument('--stage-only',action='store_true')
    p.add_argument('--packet',choices=('matter','metric'),default='matter')
    p.add_argument('--sector',choices=('Maxwell','Rarita','Einstein'),default='Maxwell')
    a=p.parse_args()
    run(a.fixture,a.inventory,a.staging,a.grade,a.stage_only,a.packet,a.sector)
