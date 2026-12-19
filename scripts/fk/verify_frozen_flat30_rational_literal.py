#!/usr/bin/env python3
"""Verify a rational lift with a bound on every cleared literal coefficient."""
import argparse
import gzip
import json
from math import gcd,lcm
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def literal_bound(prior,out,U,source_max,denominator):
    from itertools import combinations
    Z=np.load(prior/'stage.npz')
    N=320; n3=len(tuple(combinations(range(32),3))); n2=len(tuple(combinations(range(32),2)))
    V=U['V3']; di=int(Z['div']); dv=int(U['V3_den'])
    C=np.memmap(prior/'cube-raw.i16',dtype='<i2',mode='r',shape=(165,N*n3))
    H=np.fromfile(prior/'linear-raw.i32',dtype='<i4').reshape(165,N*32,2)
    S=np.fromfile(prior/'scale-raw.i32',dtype='<i4').reshape(165,n2+1,2)
    rows=np.flatnonzero(V.any(axis=(0,2)))
    den=lcm(di**3*dv,2*di*dv,2*di**2*dv,4*dv)
    l1=lambda a:int(np.abs(a.astype(np.int64)).sum(axis=-1).max())
    ns=int(np.abs(V.astype(np.int64)).sum(axis=(1,2)).max())
    sw=int(np.abs(Z['S_inv'].astype(np.int64)).sum(axis=(0,2)).max())
    hh=int(np.abs(Z['H'].astype(np.int64)).sum(axis=(0,2)).max())
    # Each exterior matrix entry is a signed minor: its absolute sum of
    # products is bounded by the product of the incoming column 1-norms.
    cap=max(max(int(np.abs(C[k].astype(np.int64)).max()) for k in rows)
                   *sw**3*hh*ns*(den//(di**3*dv)),
            l1(H[rows])*sw*hh*ns*(den//(2*di*dv)),
            l1(S[rows,:-1])*sw**2*ns*(den//(2*di**2*dv)),
            l1(S[rows,-1])*ns*(den//(4*dv)))
    count=int(np.diff(np.fromfile(out/'A3-route-offsets.u64',dtype='<u8')).max())
    y=int(np.abs(U['rhs'].astype(np.int64)).sum(axis=-1).max())
    A=cap*count*4096**3*source_max+den*denominator*y
    z=np.load(out/'metric-gauge.npz');s=int(z['denominator'])
    r=np.abs(z['real'].astype(object))+np.abs(z['imag'].astype(object))
    lens=np.diff(z['offsets']); a=z['offsets'][:-1]
    b=max((sum(r[j:j+k]) for j,k in zip(a,lens,strict=True) if k),default=0)
    M=b*source_max
    return dict(A3_denominator=den,metric_denominator=s,maximum_operator_l1=cap,
                maximum_per_word_route_count=count,maximum_metric_row_l1=b,
                A3_residual_bound=str(A),metric_residual_bound=str(M),combined_bound=str(max(A,M)))


def typed_lower_zero(template,layout):
    S=load(template/'band-stage.json'); L=load(layout)
    f=layout.parent/'flat-top-layout.npz';assert L['layout_sha256']==sh(f)
    U=np.load(f)
    case=L['donor_dimension'],tuple(L['highest_weight'])
    assert (L.get('pbw30_quadratic',False) and case in (
                (7865,(4,4,4,0,0)),(23595,(4,4,4,2,0)))) or (
                L.get('pbw29_quadratic',False) and case==(128128,(5,5,5,1,1))) or (
                L.get('pbw28_quadratic',False) and case==(182182,(6,6,6,0,0)))
    key=np.fromfile(template/'source-keys.u32',dtype='<u4').reshape(-1,3)
    grades={j:sorted(set(int(w).bit_count() for w,_,s in key if int(s)==j)) for j in (0,1)}
    assert all(grades.values())
    least_A=min(grades[0][0]-3,grades[1][0]-2)
    least_M=min(grades[0][0]-1,grades[1][0])
    for k,v in L['target_row_sizes'].items():
        kind='metric' if k.startswith('Metric') else 'A3'
        prefix='Metric' if kind=='metric' else 'A'
        assert k.startswith(prefix)
        r=int(k.removeprefix(prefix));d=S[kind].get(k,0)
        if d!=v:
            assert d==0 and r < (least_M if kind=='metric' else least_A)
            assert 'rhs_'+k not in U or not np.any(U['rhs_'+k])
    return dict(frame=grades[0],scale=grades[1],minimum_matter_output_PBW=least_A,
                minimum_metric_output_PBW=least_M)


def run(kit,prior,template,full_layout,candidate,roots,out,maximum_fields=None):
    out.mkdir(parents=True,exist_ok=True)
    R=load(roots); assert R['all_signed_roots_verified'] and R['candidate_sha256']==sh(candidate)
    assert R['source_keys_sha256']==sh(template/'source-keys.u32')
    S=load(template/'band-stage.json'); assert not S.get('literal_pivots_sha256')
    assert S['anchor_sha256']==sh(full_layout)
    for k,v in S['output_sha256'].items():assert sh(template/k)==v
    grades=typed_lower_zero(template,full_layout)
    with gzip.open(candidate,'rt') as f:y=json.load(f)['weighted_source']
    n=y['shape'][0];assert y['shape']==[n,2]
    assert n==os.stat(template/'source-keys.u32').st_size//12
    D=1
    for a,b in y['values']:
        assert isinstance(a,int) and isinstance(b,int) and b>0 and gcd(a,b)==1
        D=lcm(D,b)
        assert D.bit_length()<=R['common_denominator_bits']
    I=[a*(D//b) for a,b in y['values']]
    X=I[0::2];Y=I[1::2]; source_max=max(abs(a)+abs(b) for a,b in zip(X,Y,strict=True))
    U=np.load(template/'operands.npz')
    B=literal_bound(prior,template,U,source_max,D);M=int(B['combined_bound'])
    layout={k:U[k] for k in U.files if k!='X'}
    verified=[];prod=1
    cfg=dict(candidate_sha256=sh(candidate),root_receipt_sha256=sh(roots),template_sha256=sh(template/'band-stage.json'),
             typed_omitted_rows=grades,bound=B,
             route_compiler_source_sha256=sh(kit/'compile_frozen_Maxwell_weighted_routes.cc'))
    # Each accepted prime must verify both embeddings against the original
    # literal RHS scaled by the common denominator.
    with tempfile.TemporaryDirectory(prefix='literal-verification-',dir=out) as d:
        w=Path(d)
        for k in S['output_sha256']:
            if k!='operands.npz':os.link(template/k,w/k)
        subprocess.run(['g++','-O3','-std=c++17',str(kit/'compile_frozen_Maxwell_weighted_routes.cc'),
                        '-o',str(w/'compile-routes')],check=True)
        subprocess.run([str(w/'compile-routes'),str(w)],check=True)
        for k in ('A3-route-offsets.u64','A3-routes.bin'):assert sh(w/k)==sh(template/k)
        for p in range(2092801,2**21,4):
            if B['A3_denominator']%p==0 or B['metric_denominator']%p==0:continue
            if any(p%k==0 for k in range(3,int(p**0.5)+1,2)):continue
            i=next(j for j in range(1,p) if j*j%p==p-1)
            checks=[]
            for sign in (1,-1):
                a=i*sign%p
                K=np.fromiter(((r+a*s)%p for r,s in zip(X,Y,strict=True)),dtype=np.int64,count=n)
                z=w/'operands.npz';np.savez(z,X=K[:,None],**layout)
                put(w/'band-stage.json',dict(**{**S,'sources':1,'source_field_prime':p,
                      'source_sha256':sh(candidate),'output_sha256':{**S['output_sha256'],z.name:sh(z)}}))
                subprocess.run([os.sys.executable,str(kit/'run_frozen_flat_top_bands.py'),
                      'gpu',str(prior),str(w),'--prime',str(p),'--imag-sign',str(sign)],check=True)
                meta=load(w/'band-device.json');assert meta['imag']==a
                R0=np.load(w/f'band-mod{p}.npz')
                rhs=U['rhs']; b=(rhs[:,0]+a*rhs[:,1])%p*(D%p)%p
                A=R0['A3'][:,0]; m=R0['metric'][:,0]
                c=int(np.count_nonzero((A-b)%p)); d0=int(np.count_nonzero(m))
                checks.append(dict(imag=a,A3_nonzero=c,metric_nonzero=d0))
                if c or d0:
                    put(out/'literal-verification.json',dict(**cfg,verified=verified,failed_prime=p,
                      failed_embeddings=checks,characteristic_zero_lift_verified=False))
                    raise ValueError('the reconstructed source fails a literal field replay')
            prod*=p;verified.append(dict(prime=p,embeddings=checks))
            proven=prod>2*M
            put(out/'literal-verification.json',dict(**cfg,verified=verified,
                prime_product=str(prod),characteristic_zero_lift_verified=proven))
            if proven or maximum_fields is not None and len(verified)>=maximum_fields:break


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('kit','prior','template','full_layout','candidate','roots','out'):p.add_argument(k,type=Path)
    p.add_argument('--maximum-fields',type=int)
    run(**vars(p.parse_args()))
