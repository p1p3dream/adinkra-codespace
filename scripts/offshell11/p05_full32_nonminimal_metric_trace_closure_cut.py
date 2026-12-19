#!/usr/bin/env python3
"""Exact trace-antifield coefficient for the first coupled closure functional."""
from fractions import Fraction
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations_with_replacement
import json

import numpy as np

import p05_full32_nonminimal_metric_five_radical_euler as A


def main():
    # Bind, but do not replay, the previous transverse Euler coefficient.
    prior=(A.ROOT/'docs/11d-offshell-work/P05/'
           'p05_full32_nonminimal_metric_five_radical_euler-20261203.json')
    raw=prior.read_bytes()
    dg=sha256(raw).hexdigest()
    assert dg=='159157d121885f6838ae1d9b97269303da76b8bd76337f44e2c1457461333316'
    rec=json.loads(raw)
    for name,digest in A.BINDS.items():
        if 'susy_euler_polynomial' in name or 'h_spinor_1760' in name:
            continue
        with (A.R/name).open('rb') as f:
            assert file_digest(f,'sha256').hexdigest()==digest

    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,
              (528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,
              (528,1,11),'<i8',b'GHSTHOM1')
    pair={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    eta=np.zeros(231,dtype='O')
    for j in range(11):
        eta[sym.index((j,j))]=-1 if j==0 else 1

    @lru_cache(None)
    def derivative(stage,j):
        if stage in (0,2):
            return (QB[j].T if stage==0 else QB[j]).astype('O'),None
        array={1:JJ,3:HB,4:H2,5:H3}[stage]
        z=[array[pair[tuple(sorted((j,w)))]].astype('O') for w in (16,18)]
        if stage==3:
            weight=np.array([3]*11+[4]*55,dtype='O')[:,None]
            z=[v*weight for v in z]
        return z

    @lru_cache(None)
    def alt(word):
        if not word:
            return eta,np.zeros(231,dtype='O')
        a=b=0
        for i,j in enumerate(word):
            u,v=alt(word[:i]+word[i+1:])
            D,E=derivative(len(word)-1,j)
            r,s=D@u,D@v
            if E is not None:
                r,s=r-E@v,s+E@u
            a=a+(-1)**i*r
            b=b+(-1)**i*s
        return a,b

    real,imag=alt(tuple(rec['theta_six_word']))
    coord=int(real[0]),int(imag[0])
    assert coord==(1264275180748800,0)
    raw_ratio=Fraction(rec['coefficient_gaussian_integer_before_common_nonzero_normalizations'][0],coord[0])
    assert raw_ratio==-4 and coord[0]%65521==59260
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-trace-closure-cut-v1',
        'bound_transverse_source_receipt_sha256':dg,
        'trace_seed_dual_diagonal':[-1]+[1]*10,
        'theta_word':rec['theta_six_word'],
        'same_active_point':rec['active_pure_lambda'],
        'trace_gaussian_coefficient_before_common_normalizations':coord,
        'trace_mod_65521':59260,
        'transverse_over_trace_raw_ratio':str(raw_ratio),
        'archived_metric_euler_factor_on_this_column':'-1/16',
        'physical_ratio_for_archived_unrescaled_ell_column':str(raw_ratio*Fraction(-1,16)),
        'fills_first_L_row_with_zero_top':'Z7=(physical ratio) Theta_act Phi0(eta)',
        'scope':'The first saved closure functional only. All joint cubics and zero top hold for the correction; no global closed pair.',
    },indent=2))


if __name__=='__main__':
    main()
