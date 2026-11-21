#!/usr/bin/env python3
"""Independently verify a reconstructed PBW30 lift in the signed root rows."""
import argparse
import gzip
import json
from math import gcd,lcm
import struct
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def check_signed(path,real,imag,modulus=None):
    with path.open('rb') as f:
        x,m,n,k=struct.unpack('<8sQQQ',f.read(32))
        assert x==b'FKRSIG01' and n==len(real)==len(imag)
        f=np.fromfile(f,dtype=[('index','<u8'),('coefficient','<i8')])
    q=f['index']; a=f['coefficient']
    assert len(q)==k and np.all(q[1:]>q[:-1]) and q[-1]<m*n and np.all(a)
    u=np.zeros(m,dtype=object);v=u.copy()
    for i in range(0,k,131072):
        t=q[i:i+131072];c=a[i:i+131072].astype(object)
        rows=(t%m).astype(np.intp);cols=(t//m).astype(np.intp)
        np.add.at(u,rows,c*real[cols])
        np.add.at(v,rows,c*imag[cols])
    if modulus is not None:
        assert modulus>1
        u%=modulus
        v%=modulus
    nr=int(np.count_nonzero(u));ni=int(np.count_nonzero(v))
    return dict(rows=m,terms=k,nonzero_real_residuals=nr,nonzero_imag_residuals=ni)


def run(candidate,earlier,third,signed,pivot,source_keys,out,maximum_denominator_bits=16384):
    with gzip.open(candidate,'rt') as f:c=json.load(f)
    p=load(pivot)
    assert c['coefficients']['shape']==[p['original_shape'][1],2]
    key=np.fromfile(source_keys,dtype='<u4').reshape(-1,3)
    assert c['weighted_source']['shape']==[len(key),2]
    den=1
    for s in ('coefficients','weighted_source'):
        v=c[s]['values'];m,n=c[s]['shape']
        assert len(v)==m*n
        for x,y in v:
            assert isinstance(x,int) and isinstance(y,int) and y>0 and gcd(x,y)==1
            den=lcm(den,y)
            if den.bit_length()>maximum_denominator_bits:
                raise ValueError('candidate shared denominator is above the exact check guard')
    def integral(t):
        z=c[t]
        return np.array([a*(den//b) for a,b in z['values']],dtype=object).reshape(z['shape'])
    x,y=(integral(t) for t in ('coefficients','weighted_source'))
    assert any(y.ravel()) and not np.any(x[np.setdiff1d(np.arange(len(x)),p['pivot_columns'])])
    a=earlier/'exact-leading-sources.npz';assert load(earlier/'exact-leading-sources.json')['source_sha256']==sh(a)
    A=np.load(a);K=A['source_keys'];X=A['X'].astype(object)
    n,k=X.shape
    assert np.array_equal(key[:n],K)
    assert np.array_equal(X@x[:k],y[:n])
    t=load(third/'layout.json');s=load(signed/'layout.json')
    certificates={}
    for r,z in zip(t['leading_source_anchor_cases'],s['leading_source_anchor_cases'],strict=True):
        case=r['name'];m=r['columns']
        assert case==z['name'] and r['sha256']==z['sha256']
        S=signed/z['signed_coo'];assert sh(S)==z['signed_sha256']
        L=third/(case+'-coordinates.bin');assert sh(L)==r['source_coordinates_sha256']
        assert np.array_equal(key[n:n+m,:2],np.fromfile(L,dtype='<u4').reshape(-1,2))
        assert np.all(key[n:n+m,2]==int(r['scalar']))
        q=check_signed(S,y[n:n+m,0],y[n:n+m,1])
        assert q['rows']==r['rows']
        certificates[case]=dict(**q,input_sha256=sh(S))
        n+=m
    assert n==len(y)
    ok=all(not q['nonzero_real_residuals'] and not q['nonzero_imag_residuals'] for q in certificates.values())
    put(out,dict(candidate_sha256=sh(candidate),source_keys_sha256=sh(source_keys),
        common_denominator_bits=den.bit_length(),maximum_source_numerator_bits=max(abs(v).bit_length() for v in y.ravel()),
        earlier_exact_source_verified=True,signed_root_checks=certificates,
        all_signed_roots_verified=ok,literal_output_verified=False,characteristic_zero_lift_claim=False))
    if not ok:raise ValueError('the candidate fails independent signed root equations')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('candidate','earlier','third','signed','pivot','source_keys','out'):p.add_argument(k,type=Path)
    p.add_argument('--maximum-denominator-bits',type=int,default=16384)
    run(**vars(p.parse_args()))
