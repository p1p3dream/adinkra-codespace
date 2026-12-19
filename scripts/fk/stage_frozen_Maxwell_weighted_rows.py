#!/usr/bin/env python3
"""Cartan support and exact basis changes for the next Maxwell CUDA pass."""
import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import lcm
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import WEYL_GENERATOR, ZERO
from stage_frozen_Maxwell_top_intertwiners import action_basis, FULL


def minus(a,b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def sumw(weights,ix):
    return tuple(sum(weights[j][k] for j in ix) for k in range(5))


def halves(sw,depth=8):
    two=[]
    for start in (0,16):
        t=[defaultdict(list) for _ in range(depth+1)]
        for k in range(depth+1):
            for ix in combinations(range(start,start+16),k):
                t[k][sumw(sw,ix)].append(sum(1<<i for i in ix))
        two.append(t)
    return two


def stage_coords(spin_halves,object_weights,grade,polynomial_degree,generator=WEYL_GENERATOR):
    base=list(generator)
    base[3]-=2*polynomial_degree
    by=defaultdict(list)
    for j,t in enumerate(object_weights):
        by[t].append(j)
    res=[]
    use_complement=grade>=16
    d=32-grade if use_complement else grade
    for a in range(d+1):
        L,R=spin_halves[0][a],spin_halves[1][d-a]
        for target,fs in by.items():
            # det S is trivial, so retained PBW weight is minus the omitted one.
            missing=minus(target,base) if use_complement else minus(base,target)
            for wt,masks in L.items():
                for right in R.get(minus(missing,wt),()):
                    for left in masks:
                        m=(FULL^(left|right)) if use_complement else (left|right)
                        res.extend((m,f) for f in fs)
    res.sort()
    return np.asarray(res,dtype=np.uint32).reshape(-1,2)


def wedge(M,k):
    ds=tuple(combinations(range(len(M)),k))
    ids={x:j for j,x in enumerate(ds)}
    mat=np.zeros((len(ds),len(ds)),dtype=np.complex128)
    cols=[tuple((int(j),M[j,i]) for j in np.flatnonzero(M[:,i])) for i in range(len(M))]
    for s,I in enumerate(ds):
        for seq in product(*(cols[j] for j in I)):
            ii=tuple(i for i,_ in seq)
            if len(set(ii))<k:
                continue
            b=1+0j
            for _,x in seq:
                b*=x
            sg=(-1)**sum(x>y for j,x in enumerate(ii) for y in ii[j+1:])
            mat[ids[tuple(sorted(ii))],s]+=sg*b
    return mat


def encode(A):
    d=lcm(*(getattr(z,t).as_integer_ratio()[1] for z in A.flat for t in ('real','imag')))
    q=np.stack((A.real*d,A.imag*d),axis=-1)
    assert np.array_equal(q,q.round()) and np.max(np.abs(q),initial=0)<2**31
    return q.astype(np.int32),d


def run(fixture,out,lowest=28,complete_metric=False):
    cl=json.loads(fixture.read_text())
    sw,vw,_,_,S,V,_=action_basis(cl)
    sh=halves(sw,min(16,max(8,33-lowest)))
    VI=V.conj().T/np.sum(np.abs(V)**2,axis=0).round()[:,None]
    SI=S.conj().T/np.sum(np.abs(S)**2,axis=0).round()[:,None]
    V3,V3I,V4I=wedge(V,3),wedge(VI,3),wedge(VI,4)
    assert np.array_equal(V3I@V3,np.eye(165))
    vw3=[sumw(vw,ix) for ix in combinations(range(11),3)]
    vw4=[sumw(vw,ix) for ix in combinations(range(11),4)]
    def with_spin(t):
        return [tuple(x+y for x,y in zip(v,w,strict=True)) for v in t for w in sw]
    M=[i for i in combinations_with_replacement(range(11),2) if 8 not in i]
    mw=[sumw(vw,ix) for ix in M]
    cases={}
    plan=[
        ('A32',vw3,32,1),('A30',vw3,30,2),('A28',vw3,28,3),
        ('D31',with_spin(vw4),31,3),('D29',with_spin(vw4),29,4),
        ('Maxwell_E30',vw3,30,4),('Maxwell_E28',vw3,28,5),
        ('Rarita_E31',with_spin(vw),31,3),('Rarita_E29',with_spin(vw),29,4),
        ('Metric26',mw,26,3),('Metric24',mw,24,4),
    ]
    for e in range(26,lowest-1,-2):
        plan.extend(((f'A{e}',vw3,e,(34-e)//2),
                     (f'Maxwell_E{e}',vw3,e,(38-e)//2)))
    for k in range(27,lowest-2,-2):
        plan.extend(((f'D{k}',with_spin(vw4),k,(37-k)//2),
                     (f'Rarita_E{k}',with_spin(vw),k,(37-k)//2)))
    if complete_metric:
        # H13 has the lowest frame grade, so a single spin derivative
        # cannot give metric below grade 12.
        plan.extend((f'Metric{r}',mw,r,(32-r)//2) for r in range(22,10,-2))
    for k,F,grade,d in plan:
        cases[k]=stage_coords(sh,F,grade,d)
    for k,A in (('V3',V3),('V3I',V3I),('V4I',V4I),('SI',SI),('VI',VI)):
        n,d=encode(A)
        cases[k]=n
        cases[k+'_div']=np.array(d,dtype=np.int32)
    cases['metric_chart_fields']=np.asarray(M,dtype=np.uint16)
    out.mkdir(parents=True,exist_ok=True)
    q=out/'weighted-rows.npz'
    np.savez_compressed(q,**cases)
    note=dict(schema='11d-Maxwell-Cartan-restricted-PBW-third-band-v1',
              fixture_sha256=sha256(fixture.read_bytes()).hexdigest(),
              weighted_operand_sha256=sha256(q.read_bytes()).hexdigest(),
              sizes={k:len(v) for k,v in cases.items() if v.ndim==2 and v.shape[1]==2},
              metric_chart='Cartan symmetric tensor modulo the gradient, omit all terms containing v4_minus.')
    if lowest<28:
        note['lowest_A3_band']=lowest
    (out/'weighted-rows.json').write_text(json.dumps(note,indent=2,sort_keys=True)+'\n')
    print(note['sizes'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--lowest',type=int,choices=(28,26,24,22,20,18,16,14,12,10),default=28)
    p.add_argument('--complete-metric',action='store_true')
    a=p.parse_args()
    run(a.fixture,a.out,a.lowest,a.complete_metric)
