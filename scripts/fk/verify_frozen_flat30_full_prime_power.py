#!/usr/bin/env python3
"""Bounded CRT replay of the entire literal PBW30 layout modulo a prime power."""
import argparse
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from run_frozen_flat_top_bands import gpu
from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_prime_power import assemble
from verify_frozen_flat30_rational_literal import literal_bound, typed_lower_zero


def centered(a, p):
    return np.where(a > p//2, a-p, a)


def combine(prime, i, plus, minus):
    u=(plus+minus)*pow(2,-1,prime)%prime
    v=(plus-minus)*pow(2*i,-1,prime)%prime
    return np.column_stack((u,v))


def extend(z, M, value, prime):
    return z+M*((value-z)*pow(M,-1,prime)%prime)


def run(root,digits,kit,prior,template,full_layout,out,last):
    out.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    C,b,Y,power=assemble(root,digits,last)
    y=centered(Y['weighted_source'],power)
    t=template/'band-stage.json'; S=load(t)
    assert not S.get('literal_pivots_sha256') and S['anchor_sha256']==sh(full_layout)
    assert S['prior_sha256']==sh(prior/'stage.npz')
    for k,v in S['output_sha256'].items():assert sh(template/k)==v
    assert b['source_coordinates_sha256']==sh(template/'source-keys.u32')
    assert len(y)==(template/'source-keys.u32').stat().st_size//12
    omitted=typed_lower_zero(template,full_layout)
    U=np.load(template/'operands.npz')
    B=literal_bound(prior,template,U,max(abs(x)+abs(z) for x,z in y),1)
    bound=int(B['combined_bound'])
    A3_den=int(B['A3_denominator']); M_den=int(B['metric_denominator'])
    assert math.gcd(power,A3_den*M_den)==1
    layout={k:U[k] for k in U.files if k!='X'}
    rhs=U['rhs']
    crt=[]
    product=1
    sums=None
    opts=dict(prime_power=str(power),prime_power_bits=power.bit_length(),digits=last,
        literal_stage_sha256=sh(t),lift_anchor_sha256=C['anchor_receipt_sha256'],
        source_coordinates_sha256=b['source_coordinates_sha256'],bound=B,typed_omitted_rows=omitted,
        selected_digit_sha256=[d['digit_sha256'] for d in C['digits'][:last]],
        literal_routes_sha256={k:sh(template/k) for k in ('A3-routes.bin','A3-route-offsets.u64')})
    with tempfile.TemporaryDirectory(prefix='full-power-ring-',dir=out) as d:
        w=Path(d)
        # Regenerate routes instead of relying on any unverified cached rows.
        for k in S['output_sha256']:
            if k!='operands.npz':os.link(template/k,w/k)
        exe=w/'compile-routes'
        subprocess.run(['g++','-O3','-std=c++17',str(kit/'compile_frozen_Maxwell_weighted_routes.cc'),'-o',str(exe)],check=True)
        subprocess.run([str(exe),str(w)],check=True)
        for k,v in opts['literal_routes_sha256'].items():assert sh(w/k)==v
        for q in range(2092801,2**21,4):
            if (A3_den*M_den)%q==0 or q==C['prime']:continue
            if any(q%k==0 for k in range(3,math.isqrt(q)+1,2)):continue
            i=next(j for j in range(1,q) if j*j%q==q-1)
            E=[]
            for sign in (1,-1):
                u=sign*i%q
                X=np.fromiter(((v+u*z)%q for v,z in y),dtype=np.int64,count=len(y))[:,None]
                f=w/'operands.npz';np.savez(f,X=X,**layout)
                T={**S,'sources':1,'source_field_prime':q,'source_sha256':sh(f),
                   'output_sha256':{**S['output_sha256'],f.name:sh(f)}}
                put(w/'band-stage.json',T)
                tick=time.monotonic()
                gpu(prior,w,q,sign)
                report=load(w/'band-device.json')
                body=w/f'band-mod{q}.npz'
                assert report['imag']==u and report['output_sha256']==sh(body)
                with np.load(body) as z:
                    a=z['A3'][:,0].astype(np.int64)
                    m=z['metric'][:,0].astype(np.int64)
                    residual=np.r_[(a-(rhs[:,0]+u*rhs[:,1])%q)*(A3_den%q),m*(M_den%q)]%q
                E.append(residual)
                print('field',q,'sign',sign,'seconds',round(time.monotonic()-tick,3),flush=True)
            pair=combine(q,i,*E)
            if sums is None:sums=np.zeros(pair.shape,dtype=object)
            sums=extend(sums,product,pair,q)
            product*=q
            crt.append(dict(prime=q,imag=i))
            put(out/'crt-progress.json',dict(accepted=crt,product_bits=product.bit_length(),
                    required_bits=(2*bound).bit_length(),rows=len(sums)))
            if product>2*bound:break
    assert product>2*bound
    exact=centered(sums,product)
    assert all(abs(x)<=bound for x in exact.ravel())
    fail=np.flatnonzero(np.any(np.remainder(exact,power)!=0,axis=1))
    na=len(rhs); nm=len(exact)-na
    assert na==sum(S['A3'].values()) and nm==sum(S['metric'].values())
    put(out/'literal-full-prime-power.json',dict(**opts,crt=crt,CRT_product=str(product),
        literal_A3_rows=na,literal_metric_rows=nm,typed_total_rows=sum(load(full_layout)['target_row_sizes'].values()),
        outside_fit_covered=True,nonzero_residual_rows_mod_power=int(len(fail)),
        first_failing_rows=[dict(row=int(j),real=str(exact[j,0]%power),
                                 imag=str(exact[j,1]%power)) for j in fail[:16]],
        full_literal_layout_zero_mod_power=not len(fail),characteristic_zero_claim=False,
        wall_seconds=time.monotonic()-start))
    print('complete full-layout ring replay, nonzero residual rows:',len(fail),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','digits','kit','prior','template','full_layout','out'):p.add_argument(k,type=Path)
    p.add_argument('--last',type=int,required=True)
    run(**vars(p.parse_args()))
