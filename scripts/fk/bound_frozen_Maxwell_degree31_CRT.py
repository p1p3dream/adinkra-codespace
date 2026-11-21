#!/usr/bin/env python3
"""Conservative integer bounds for exact Gaussian reconstruction of DA3."""

import argparse
from itertools import combinations
import json
from math import isqrt,prod
from pathlib import Path

import numpy as np


def primes():
    return [p for p in range(257,4,-4) if all(p%k for k in range(2,isqrt(p)+1))]


def run(stage,compiled,out,Euler=None):
    native=json.loads(compiled.read_text())
    x=np.load(stage/'stage.npz')
    X=np.abs(x['X'])
    O=x['offsets']
    routes=x['routes']
    d=int(x['div'])
    s=np.abs(x['S_inv'].astype(np.int64)).sum(axis=-1)
    h=np.abs(x['H'].astype(np.int64)).sum(axis=-1)
    b=np.abs(x['B'].astype(np.int64)).sum(axis=-1)
    S=int(s.max())
    H=int(h.sum(axis=0).max())
    C3=320*4960
    L=320*32
    # Every number here bounds the Gaussian l1 norm.  The common A3
    # denominator is 4*d^3.  Overcount zero entries in raw matrix rows.
    bank=[
        4*native['cubic_max']*H*4960*6*S**3,
        2*d*d*native['twice_linear_max']*H*32*S,
        2*d*native['scaled_scalar_max']*496*2*S*S,
        d**3*native['scaled_scalar_max'],
    ]
    limits=[]
    maxx=X.max(axis=1)
    max_route_product=0
    for a,bx in zip(O[:-1],O[1:]):
        sub=routes[a:bx]
        c=np.abs(sub[:,2])+np.abs(sub[:,3])
        v=0
        for group,lo,hi in ((0,0,C3),(1,C3,C3+L),(2,C3+L,C3+L+496),(3,C3+L+496,C3+L+497)):
            take=(sub[:,0]>=lo)&(sub[:,0]<hi)
            ins=sub[take,1]
            # Sum max over all columns on each route, using Python ints
            # so even the pessimistic estimate is checked without overflow.
            raw=sum(int(y)*int(z) for y,z in zip(c[take],maxx[ins]))
            max_route_product=max(max_route_product,raw)
            v+=bank[group]*raw
        limits.append(v)
    Q={k:j+1 for j,k in enumerate(combinations(range(32),2))}
    da=0
    for k in range(32):
        v=[limits[Q[tuple(sorted((k,j)))]] if k!=j else 0 for j in range(32)]
        for col in s.T:
            # A3_30 wedge and A3_32 contraction, plus raw spin transport.
            da=max(da,sum(int(t)*(v[j]+int(b[j,k])*limits[0]) for j,t in enumerate(col)))
    P=np.load(stage/'raw-DA3-primitive-curl.npz')
    row=np.zeros(10560,dtype=np.int64)
    np.add.at(row,P['rows'],np.abs(P['real'])+np.abs(P['imag']))
    bound=da*int(row.max())
    euler={}
    if Euler is not None:
        E=np.load(Euler)
        for name,common in (('Maxwell',d*max(limits)),('Rarita',da)):
            op=E[name].astype(np.int64)
            bnd=common*int(np.abs(op).sum(axis=(1,2)).max())
            euler[name]=str(bnd)
    pool=[]
    for p in primes():
        assert d%p and 4%p
        pool.append(p)
        if prod(pool)>2*max(bound,max(limits),*(int(k) for k in euler.values())):
            break
    assert prod(pool)>2*bound
    data=dict(schema='11d-frozen-Maxwell-degree31-CRT-capacity-v1',
         A3_common_denominator=4*d**3,descendant_common_denominator_without_primitive_scale=4*d**4,
         primitive_scale_held_in_output=2160,operator_numerator_bounds=list(map(str,bank)),
         maximum_weighted_route_sum=str(max_route_product),
         A3_numerator_abs_bounds_by_word=list(map(str,limits)),
         descendant_numerator_abs_bound=str(bound),descendant_bound_bits=bound.bit_length(),
         additional_Euler_numerator_abs_bounds=euler,
         primes=pool,prime_product=str(prod(pool)),prime_product_bits=prod(pool).bit_length())
    out.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print('bound bits',bound.bit_length(),'number of primes',len(pool),pool,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('stage','compiled','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--Euler',type=Path)
    z=p.parse_args()
    run(z.stage,z.compiled,z.out,z.Euler)
