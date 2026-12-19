#!/usr/bin/env python3
"""Exact scalar parts of all six physical packets from five root relations."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import gcd,lcm
from pathlib import Path
import struct

import numpy as np

from count_frozen_physical_anchor_packets import minus
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices,sh
from stage_frozen_Maxwell_next_recoupled import mask_actions
from stage_frozen_Maxwell_weighted_rows import halves


def slots(T,r,w):
    # Use the exterior complement when evaluating the high PBW grades.
    m=min(r,32-r)
    q=tuple(-x for x in w) if r>16 else w
    ans=[]
    for a in range(m+1):
        L,R=T[0][a],T[1][m-a]
        for v,z in L.items():
            for h,k in product(z,R.get(minus(q,v),())):
                u=h|k
                ans.append(u^0xffffffff if r>16 else u)
    assert len(set(ans))==len(ans)
    return sorted(ans)


def roots_at_anchor(fixture):
    F,A=root_matrices(json.loads(fixture.read_bytes()))
    roots=[]
    for i,a in enumerate(SIM):
        E,F0=A[POS.index(a)]
        r=(F0 if not i else E)[0]
        den=lcm(*(c.denominator for col in r for c in col.values()))
        roots.append(tuple({j:int(v*den) for j,v in d.items()} for d in r))
    return F[0],roots


def stage(name,T,rots,r,w,expected,path):
    X=slots(T,r,w)
    Y=[]
    blocks=[]
    for D in rots:
        rows={}
        for i,u in enumerate(X):
            for v,c in mask_actions(u,D):
                rows.setdefault(v,{})[i]=Q(c)
        blocks.append(len(rows))
        Y.extend(rows[k] for k in sorted(rows))
    n,m=len(X),len(Y)
    rank,free,coeff=sparse_eliminate(Y,n)
    assert rank+len(free)==n and len(free)==expected
    W=np.zeros((n,len(free)),dtype=np.int64)
    for j,s in enumerate(free):
        C=[a.get(s,0) for a in coeff]
        t=lcm(*(Q(x).denominator for x in C))
        v=[int(x*t) for x in C]
        g=gcd(*v)
        assert 0<g and max(map(abs,v))<2**60
        W[:,j]=[x//g for x in v]
    for eq in Y:
        assert all(sum(c*int(W[k,j]) for k,c in eq.items())==0 for j in range(len(free)))
    file=path/(name+'.npz')
    np.savez_compressed(file,masks=np.asarray(X,dtype=np.uint32),values=W)
    A=[]
    for i,y in enumerate(Y):
        for k,c in y.items():
            u=int(c)%257
            if u:A.append(((k*m+i)<<16)|u)
    q=path/(name+'.coo')
    data=np.array(sorted(A),dtype='<u8')
    with q.open('wb') as out:
        out.write(struct.pack('<8sQ',b'FKRCOO01',len(data)))
        data.tofile(out)
    return dict(slot=name,rows=m,columns=n,highest_kernel_dimension=len(free),rank=rank,
                exact_substitution_checks=m*len(free),nonzero=len(A),rows_per_root=blocks,
                operands_sha256=sh(file),coo_sha256=sh(q),coo=q.name,operands=file.name)


def run(fixture,inventory,out):
    out.mkdir(parents=True,exist_ok=True)
    spin,A=roots_at_anchor(fixture);T=halves(spin,16)
    J=json.loads(inventory.read_text())
    cases=[]
    for packet in J['packets']:
        s=packet['sector'];q=packet['packet']
        G=next(g for g in packet['carriers'] if g['field']=='scale')
        cov=[]
        for r in G['grades']:
            if not r['open_pair_coordinates']:
                continue
            n,d=r['exterior_degree'],r['momentum_degree']
            name=f'{s}-{q}-scale{n}-p{d}'
            a=stage(name,T,A,n,tuple(r['anchor_weight']),r['hom_dimension'],out)
            assert a['columns']==r['open_pair_coordinates']
            cov.append(a)
        assert sum(r['highest_kernel_dimension'] for r in cov)==G['total_intertwiners']
        cases.append(dict(sector=s,packet=q,complete_scale_dimension=G['total_intertwiners'],blocks=cov))
        print(s,q,G['total_intertwiners'],'complete exact scale vectors',flush=True)
    (out/'exact-scale-seal.json').write_text(json.dumps(dict(
         schema='11d-physical-six-packets-complete-exact-scale-anchors-v1',fixture_sha256=sh(fixture),
         inventory_sha256=sh(inventory),cases=cases,scope='Complete scalar input spaces, no physical output constraint imposed.'),
         indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','inventory','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.fixture,a.inventory,a.out)
