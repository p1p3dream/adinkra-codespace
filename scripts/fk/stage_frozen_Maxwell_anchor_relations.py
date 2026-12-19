#!/usr/bin/env python3
"""Stage the complete simple-root powers on literal open-pair Maxwell slots."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices,sh
from stage_frozen_Maxwell_next_recoupled import mask_actions
from stage_frozen_Maxwell_weighted_rows import halves,stage_coords


def exact_actions(cl,plane_permutation=None):
    frame,root_data=root_matrices(cl)
    wt=[3,1,2,0,4] if plane_permutation is None else plane_permutation
    assert sorted(wt)==list(range(5))
    roots=[]
    for a in SIM:
        # wt[new simple-frame coordinate] is its old coordinate.  The
        # array representation of a root transforms by the inverse list.
        a=tuple(a[wt.index(j)] for j in range(5))
        if next(v for v in a if v)>0:
            e,f=root_data[POS.index(a)]
        else:
            f,e=root_data[POS.index(tuple(-v for v in a))]
        pairs=[]
        for S,V,H in (e,f):
            d=lcm(*(x.denominator for A in (S,H) for v in A for x in v.values()))
            pairs.append(tuple(tuple({i:int(x*d) for i,x in a.items()} for a in A) for A in (S,H)))
        roots.append((a,*pairs))
    return frame,roots


def step(v,A,scalar):
    E,H=A
    out=defaultdict(int)
    for (m,h),a in v.items():
        for new,c in mask_actions(m,E):
            out[new,h]+=c*a
        if not scalar:
            for i,c in H[h].items():
                out[m,i]+=c*a
    return {key:x for key,x in out.items() if x}


def stage(case,rows,cols,roots,d,scalar,short,p=257,donor_lower_root=3,
          donor_lower_powers=None,signed_coo=None):
    lower=(donor_lower_root,) if isinstance(donor_lower_root,int) else tuple(donor_lower_root)
    power=donor_lower_powers or tuple(2 if k in lower else 1 for k in range(len(roots)))
    out=[]
    row0=0
    norms=[]
    ranges=[]
    for k,(weight,E,F) in enumerate(roots):
        for side,order,act in (('E',d+1 if k==0 else 1,E),('F',power[k],F)):
            if short and not((k==0 and side=='F') or (k>0 and side=='E')):
                continue
            ix={}
            Q0=[]
            for j,(m,h) in enumerate(rows):
                v={(m,h):1}
                for _ in range(order):
                    v=step(v,act,scalar)
                    if not v:break
                for key,c in v.items():
                    ix.setdefault(key,len(ix))
                    Q0.append((ix[key],j,c))
            if Q0:
                u,v,s=np.asarray(Q0,dtype=np.int64).T
                N=np.zeros(len(ix),dtype=np.int64)
                np.add.at(N,u,np.abs(s))
                bound=int(N.max())*int(np.abs(cols).max(initial=0))
                assert bound<2**62
                for first in range(0,cols.shape[1],4):
                    x=cols[:,first:first+4]
                    Y=np.zeros((len(ix),x.shape[1]),dtype=np.int64)
                    np.add.at(Y,u,s[:,None]*x[v,:])
                    assert not Y.any(),(case,k,side)
                out.append((u+row0,v,s if signed_coo is not None else s%p))
                norms.append(bound)
            ranges.append(dict(simple=k+1,root=weight,direction=side,power=order,
                               target_coordinates=len(ix),nonzero=len(Q0)))
            row0+=len(ix)
    if out:
        r,u,c=(np.concatenate(x) for x in zip(*out,strict=True))
        if signed_coo is not None:
            a=(r+u*row0).astype('<u8')
            I=np.argsort(a)
            assert np.all(a[I][1:]>a[I][:-1]) and np.all(c!=0)
            record=np.empty(len(a),dtype=[('index','<u8'),('coefficient','<i8')])
            record['index']=a[I];record['coefficient']=c[I]
            with signed_coo.open('wb') as f:
                f.write(struct.pack('<8sQQQ',b'FKRSIG01',row0,len(rows),len(a)))
                record.tofile(f)
            c=c%p
        keep=c!=0
        coo=(((r[keep]+u[keep]*row0).astype(np.uint64)<<16)|c[keep].astype(np.uint64)).astype('<u8')
        coo.sort()
        assert np.all(coo[1:]>>16>coo[:-1]>>16)
    else:
        coo=np.array([],dtype='<u8')
    with case.open('wb') as f:
        f.write(struct.pack('<8sQ', b'FKRCOO01', len(coo))); coo.tofile(f)
    return dict(rows=row0,columns=len(rows),verified_known_image_columns=cols.shape[1],
                exact_known_source_substitutions=True,integer_dot_bound=max(norms,default=0),
                coo=case.name,sha256=sh(case),root_power_cases=ranges,
                **({'signed_coo':signed_coo.name,'signed_sha256':sh(signed_coo)}
                   if signed_coo is not None and out else {}))


def run(fixture,prior,inventory,out,maximum,short):
    out.mkdir(parents=True,exist_ok=True)
    F,roots=exact_actions(json.loads(fixture.read_bytes()))
    counts=json.loads(inventory.read_text())['packets'][0]
    cases={}
    for C in counts['carriers']:
        s=C['field']=='scale'
        for b in C['grades']:
            if b['momentum_degree']<=maximum and b['open_pair_coordinates']:
                cases[s,b['exterior_degree']]=b
    z=np.load(prior)
    W=z['source_keys']; X=z['X']
    sw,_,hw,*_=F
    ht=halves(sw,max(0,max(32-r for _,r in cases)))
    results=[]
    for (s,r),b in cases.items():
        Y=np.array([int(k[2])==s and int(k[0]).bit_count()==r for k in W],dtype=bool)
        labels=W[Y]
        mask=X[Y]
        cols=np.flatnonzero(np.any(mask,axis=0))
        assert len(cols)==b['hom_dimension'],(s,r,len(cols),b['hom_dimension'])
        d=b['momentum_degree']
        new=stage_coords(ht,[(0,)*5] if s else hw,r,d)
        assert len(new)==b['open_pair_coordinates']
        coords=[tuple(map(int,x)) for x in new]
        assert len(set(coords))==len(coords)
        I={k:j for j,k in enumerate(coords)}
        addr=[I[tuple(map(int,k[:2]))] for k in labels]
        G=np.zeros((len(coords),len(cols)),dtype=np.int64)
        assert len(set(addr))==len(addr)
        G[addr]=mask[:,cols]
        name=f"{'scale' if s else 'H'}{r}"
        R=stage(out/(name+'.coo'),coords,G,roots,d,s,short)
        print(name,R['rows'],R['columns'],len(cols),flush=True)
        results.append(dict(slot=name,momentum_degree=d,kernel_dimension_ceiling=len(cols),
                            exact_known_columns=cols.tolist(),**R))
    doc=dict(schema='11d-frozen-Maxwell-complete-simple-root-anchor-replay-v1',
              weight_coordinate_normalization='doubled Cartan; plane 4 moved to the first position',
              short_five_root_presentation=short,
              stage_sha256=sh(prior),inventory_sha256=sh(inventory),
              claimed_scope='Exact substitution for old literal source columns. Completeness follows from the abstract tensor presentation.',cases=results)
    (out/'anchor-stage.json').write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('fixture','prior','inventory','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--max-power',type=int,default=1)
    p.add_argument('--short',action='store_true')
    a=p.parse_args()
    run(a.fixture,a.prior,a.inventory,a.out,a.max_power,a.short)
