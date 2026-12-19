#!/usr/bin/env python3
"""One literal theta-six cofactor of the metric Euler seed, no dense expansion."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / 'results'
BINDS = {
    'h_spinor_1760_physical_join_v1/device_report.json.basis.bin':
        '9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044',
    'component_susy_euler_polynomial_v1/device.json.bin':
        '478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e',
    'component_susy_gauge_polynomial_v1/device.json.bin':
        'df9708491406e7dc6a6ba8849b1f0903a69002b7b30b7bc241bedaaae72f6600',
    'component_boson_closure_gauge_homotopy_v1/device.json.bin':
        '6bf6ee8ae71833f724b5c9733ef6efff87b88a92ee09f6dd6d34dcf44bf56ba2',
    'component_fermion_closure_euler_homotopy_v1/device.json.bin':
        '76e8081dda72202b5da1225f9df88ac1b668d2eb9d7cfee00e29545630dd715e',
    'component_reducibility_closure_homotopy_v1/device.json.bin':
        '65f1d2cfce19cd749a5094e214a641a8bfb8cb735e5ebe0eb11ef0e0d09d66cd',
}


def load(dirname, offset, shape, dtype, magic, file='device.json.bin'):
    p = R/dirname/file
    with p.open('rb') as f:
        assert f.read(8) == magic
    return np.memmap(p,offset=offset,shape=shape,dtype=dtype,mode='r')


def main():
    for k,h in BINDS.items():
        with (R/k).open('rb') as f:
            from hashlib import file_digest
            assert file_digest(f,'sha256').hexdigest()==h
    frame='h_spinor_1760_physical_join_v1'
    basis='device_report.json.basis.bin'
    G=load(frame,16392,(11,32,32),'i1',b'H1760MJ1',basis).astype(np.int64)
    C=load(frame,16392+11264,(32,32),'i1',b'H1760MJ1',basis).astype(np.int64)
    K,L=G[0]-G[1],G[0]+G[1]
    assert not K[:,:16].any() and (K[:,16:]!=0).any(axis=0).all()
    assert not L[:,16:].any() and (L[:,:16]!=0).any(axis=0).all()
    CG=C@G
    a,b=16,18
    assert not (CG[:,a,a]-CG[:,b,b]).any()
    assert not (CG[:,a,b]+CG[:,b,a]).any()
    CQ=C@G[0]@G[10]
    assert int(CQ[a,a]-CQ[b,b])==-2

    E=load('component_susy_euler_polynomial_v1',56,(66,232,232),'<i2',b'EQSUSYP1')
    axes=list(combinations_with_replacement(range(11),2))
    x=np.zeros(232,dtype=np.int64)
    for i in ((0,0),(0,1),(1,1)):
        x[axes.index(i)]=1
    raw=(E[0]-E[1]+E[11])@x
    assert not raw[66:].any()
    y=raw[:231].astype('O')
    assert all(y[axes.index((i,i))]==4 for i in range(2,11))
    assert sum(bool(z) for z in y)==9

    QB=load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    J=load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
           (528,352,352),'<i2',b'FERMEUH1')
    H2=load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
            (528,1,11),'<i8',b'GHSTHOM1')
    pairs={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    letters=(1,2,4,7,14,31)

    @lru_cache(None)
    def matrices(stage,j):
        if stage in (0,2):
            return (QB[j].T if stage==0 else QB[j]).astype('O'),None
        D={1:J,3:HB,4:H2,5:H3}[stage]
        z=[D[pairs[tuple(sorted((j,w)))]].astype('O') for w in (a,b)]
        if stage==3:
            weight=np.array([3]*11+[4]*55,dtype='O')[:,None]
            z=[v*weight for v in z]
        return z

    @lru_cache(None)
    def alternating(word):
        if not word:
            return y,np.zeros(231,dtype='O')
        r=s=0
        for i,j in enumerate(word):
            u,v=alternating(word[:i]+word[i+1:])
            A,B=matrices(len(word)-1,j)
            first,second=A@u,A@v
            if B is not None:
                first,second=first-B@v,second+B@u
            sign=(-1)**i
            r=r+sign*first;s=s+sign*second
        return r,s

    real,imag=alternating(letters)
    result=int(real[0]),int(imag[0])
    assert result==(-5057100722995200,0)
    prime,ii=65521,24297
    assert ii**2%prime==prime-1 and (result[0]+ii*result[1])%prime==25044
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-five-radical-euler-v1',
        'bound_archives_sha256':BINDS,
        'frame':'Majorana archived symbols; k=(e0-e1)/2, ell-column=(e0+e1)^2',
        'active_pure_lambda':[[16,1,0],[18,0,1]],
        'nonzero_bivector_0_10':[-2,0],
        'theta_six_word':letters,
        'five_radical_word':letters[:5],
        'remaining_active_theta':letters[-1],
        'raw_Boson_Euler_transverse_diagonal_value':4,
        'six_derivative_blocks':['BF^T','J','BF','weighted HB','H2','H3'],
        'Theta_subset_states':alternating.cache_info().currsize,
        'coefficient_gaussian_integer_before_common_nonzero_normalizations':result,
        'residue':{'prime':prime,'sqrt_minus_one':ii,'value':25044},
        'new_six_charge_row':['R_0 R_1 R_2 R_4 R_7 R_14','spectator dual to R_0'],
        'scope':'A literal nonzero Euler component and one definite inhomogeneous row; no complete annihilator claim.',
    },indent=2))


if __name__=='__main__':
    main()
