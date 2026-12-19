#!/usr/bin/env python3
"""Verify the literal PBW30 image over Q(i) with an exact short-CRT operator bank."""
import argparse
import fcntl
import gzip
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

from run_frozen_flat_top_bands import wide_cartan_bank
from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_rational_literal import literal_bound, typed_lower_zero


def exact_bank(prior, U, off, routes, cap, den):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device, N, TRI, PAIR
    stride=N*(len(TRI)+32)+len(PAIR)+1
    V=U['V3'];n=len(V)
    rows,ok=(U[k] for k in ('A3_by_word','A3_by_word_valid'))
    assert len(rows)==len(off)-1 and rows.shape[:2]==ok.shape
    mask=np.zeros((n,stride),dtype=bool)
    for j,(a,b) in enumerate(zip(off[:-1],off[1:],strict=True)):
        kinds=rows[j,ok[j],0]
        cols=routes[a:b,0]
        if len(cols):
            assert cols.min()>=0 and cols.max()<stride
            for i in kinds:mask[i,cols]=True
    keys=np.flatnonzero(mask)
    del mask
    g=torch.as_tensor(keys,device='cuda',dtype=torch.int64)
    Z=np.load(prior/'stage.npz')
    re=np.zeros(len(keys),dtype=np.int64);im=re.copy()
    M=1;used=[]
    for p in range(2092801,2**21,4):
        if den%p==0 or any(p%d==0 for d in range(3,math.isqrt(p)+1,2)):continue
        assert M*p<2**63
        i=next(z for a in range(2,100) if (z:=pow(a,(p-1)//4,p))**2%p==p-1)
        x=[]
        for a in (i,p-i):
            d=Device(p,a,wide=True)
            C=wide_cartan_bank(d,prior,Z,V,int(U['V3_den']))
            assert C.shape==(n,stride) and C.is_contiguous()
            x.append(((C.view(-1)[g].to(torch.int64)*(den%p))%p).cpu().numpy())
            del C
        a,b=x
        r=(a+b)*pow(2,-1,p)%p
        t=(a-b)*pow(2*i,-1,p)%p
        e=pow(M,-1,p)
        re+=M*(((r-re)%p)*e%p)
        im+=M*(((t-im)%p)*e%p)
        M*=p;used.append(dict(prime=p,imag=i))
        print('literal operator bank',len(keys),'slots, modulus bits',M.bit_length(),flush=True)
        if M>2*cap:break
    assert M>2*cap
    np.subtract(re,M,out=re,where=re>M//2)
    np.subtract(im,M,out=im,where=im>M//2)
    assert int(np.abs(re).max(initial=0))<=cap and int(np.abs(im).max(initial=0))<=cap
    return keys,re,im,stride,used,M


def load_or_build_bank(cache,prior,template,U,off,data,cap,den,route_hashes):
    if cache is None:
        return exact_bank(prior,U,off,data,cap,den),None,False
    cache.mkdir(parents=True,exist_ok=True)
    info=dict(schema='frozen-factored-signed-literal-bank-v1',
        input_sha256={k:sh(prior/k) for k in ('stage.npz','cube-raw.i16','linear-raw.i32','scale-raw.i32')},
        literal_stage_sha256=sh(template/'band-stage.json'),
        route_sha256=route_hashes,operator_bound=cap,denominator=den)
    packet=cache/'signed-bank.npz'
    note=cache/'signed-bank.json'
    with (cache/'.build.lock').open('a') as lk:
        fcntl.flock(lk,fcntl.LOCK_EX)
        if note.exists():
            r=load(note)
            assert all(r[k]==v for k,v in info.items())
            assert sh(packet)==r['payload_sha256']
            with np.load(packet) as s:
                keys,re,im=(s[k] for k in ('keys','real','imag'))
            stride=r['stride'];fields=r['fields'];M=int(r['CRT_product'])
            assert M==math.prod(q['prime'] for q in fields) and M>2*cap
            assert all(q['imag']**2%q['prime']==q['prime']-1 for q in fields)
            assert keys.shape==re.shape==im.shape==(r['entries'],)
            assert np.all(keys[1:]>keys[:-1]) and 0<=keys.min()<keys.max()<len(U['V3'])*stride
            assert max(int(np.abs(x).max()) for x in (re,im))<=cap
            return (keys,re,im,stride,fields,M),sh(note),True
        keys,re,im,stride,fields,M=exact_bank(prior,U,off,data,cap,den)
        tmp=cache/f'.signed-{os.getpid()}.npz'
        np.savez(tmp,keys=keys,real=re,imag=im)
        os.replace(tmp,packet)
        tmp=cache/f'.signed-{os.getpid()}.json'
        put(tmp,{**info,'payload_sha256':sh(packet),'fields':fields,'CRT_product':str(M),
            'stride':stride,'entries':len(keys)})
        os.replace(tmp,note)
        return (keys,re,im,stride,fields,M),sh(note),False


def verify(kit,prior,template,layout,candidate,roots,out,operator_cache=None):
    start=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    R=load(roots)
    assert R['all_signed_roots_verified'] and R['candidate_sha256']==sh(candidate)
    assert R['source_keys_sha256']==sh(template/'source-keys.u32')
    with gzip.open(candidate,'rt') as f:y=json.load(f)['weighted_source']
    assert y['shape']==[(template/'source-keys.u32').stat().st_size//12,2]
    D=1
    for a,b in y['values']:
        assert isinstance(a,int) and isinstance(b,int) and b>0 and math.gcd(a,b)==1
        D=math.lcm(D,b)
    assert D.bit_length()<=R['common_denominator_bits'] and len(y['values'])==2*y['shape'][0]
    xy=np.array([a*(D//b) for a,b in y['values']],dtype=object).reshape(-1,2)
    assert max(abs(a).bit_length() for a in xy.ravel())<=R['maximum_source_numerator_bits']
    receipt=apply_literal(kit,prior,template,layout,xy,D,out,operator_cache=operator_cache)
    ok=receipt['literal_nonzero_residual_rows']==0
    put(out/'literal-factored-exact.json',dict(**receipt,candidate_sha256=sh(candidate),
        root_receipt_sha256=sh(roots),characteristic_zero_lift_verified=ok,
        total_wall_seconds=time.monotonic()-start))
    print('exact factored complete literal residuals:',receipt['literal_nonzero_residual_rows'],flush=True)


def apply_literal(kit,prior,template,layout,xy,D,out,modulus=None,operator_cache=None,
                  bounded_phase_memory=False):
    start=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    assert xy.shape==((template/'source-keys.u32').stat().st_size//12,2)
    assert D>0 and (modulus is None or (D==1 and modulus>1))
    t=template/'band-stage.json';S=load(t)
    assert not S.get('literal_pivots_sha256') and S['anchor_sha256']==sh(layout)
    assert S['prior_sha256']==sh(prior/'stage.npz')
    for k,v in S['output_sha256'].items():assert sh(template/k)==v
    omitted=typed_lower_zero(template,layout)
    with np.load(template/'operands.npz') as u:
        U={k:u[k] for k in ('V3','V3_den','A3_by_word','A3_by_word_valid','rhs')}
    B=literal_bound(prior,template,U,1,0)
    den=int(B['A3_denominator']);bank_cap=int(B['maximum_operator_l1'])
    assert modulus is None or math.gcd(modulus,den*int(B['metric_denominator']))==1
    shs={k:sh(template/k) for k in ('A3-routes.bin','A3-route-offsets.u64')}
    with tempfile.TemporaryDirectory(prefix='rational-direct-routes-',dir=out) as d:
        w=Path(d)
        for k in S['output_sha256']:
            if k!='operands.npz':os.link(template/k,w/k)
        exe=w/'compile-routes'
        subprocess.run(['g++','-O3','-std=c++17',str(kit/'compile_frozen_Maxwell_weighted_routes.cc'),
                        '-o',str(exe)],check=True)
        subprocess.run([str(exe),str(w)],check=True)
        assert all(sh(w/k)==v for k,v in shs.items())
    off=np.fromfile(template/'A3-route-offsets.u64',dtype='<u8')
    data=np.memmap(template/'A3-routes.bin',mode='r',dtype='<i4',shape=(int(off[-1]),3))
    packed,bank_hash,reused=load_or_build_bank(operator_cache,prior,template,U,off,data,bank_cap,den,shs)
    keys,re,im,stride,fields,M=packed
    midpoint=time.monotonic()
    # Fold exact integer phase and Clifford powers against the source. The
    # bank is already denominator-cleared, so not a single source bit is
    # reduced before this independent integer application.
    half=0 if bounded_phase_memory else 4
    xr=np.zeros((5 if bounded_phase_memory else 9,len(xy)),dtype=object);xi=xr.copy()
    for q in range(1,5):
        z=xy*((-1)**((q-1)//2))*4096**(q-1)
        a,b=(z[:,0],z[:,1]) if q%2 else (-z[:,1],z[:,0])
        xr[half+q],xi[half+q]=a,b
        if not bounded_phase_memory:
            xr[4-q],xi[4-q]=-a,-b
    links,mask=(U[k] for k in ('A3_by_word','A3_by_word_valid'))
    rhs=U['rhs'].astype(object)*D*den
    seen=np.zeros(len(rhs),dtype=bool);fail=[];rhs_nonzero=0
    terms=0
    for j,(a,b) in enumerate(zip(off[:-1],off[1:],strict=True)):
        bank,src,phase=data[a:b].T
        assert not len(src) or (int(src.min())>=0 and int(src.max())<len(xy))
        assert not len(phase) or (int(phase.min())>=-4 and int(phase.max())<=4)
        ap=np.abs(phase) if bounded_phase_memory else half+phase
        x,z=xr[ap,src],xi[ap,src]
        kept=(x!=0)|(z!=0)
        x,z,bank=x[kept],z[kept],bank[kept]
        sign=np.sign(phase[kept]).astype(np.int64) if bounded_phase_memory else None
        for f,r in links[j,mask[j]]:
            assert not seen[r];seen[r]=True
            codes=f*stride+bank
            pos=np.searchsorted(keys,codes)
            assert np.array_equal(keys[pos],codes)
            if sign is not None:
                c=(re[pos]*sign).astype(object);i=(im[pos]*sign).astype(object)
            else:
                c=re[pos].astype(object);i=im[pos].astype(object)
            v=c@x-i@z;u=i@x+c@z
            terms+=len(pos)
            if modulus is not None:v,u=v%modulus,u%modulus
            rhs_nonzero+=int(v!=0 or u!=0)
            er,ei=rhs[r]
            if modulus is not None:er,ei=er%modulus,ei%modulus
            if v!=er or u!=ei:fail.append(int(r))
    assert np.all(seen)
    G=np.load(template/'metric-gauge.npz')
    o,ids=G['offsets'],G['indices'];mfail=[]
    v,w=G['real'].astype(object),G['imag'].astype(object)
    for j,(a,b) in enumerate(zip(o[:-1],o[1:],strict=True)):
        if a==b:continue
        x,z=xy[ids[a:b]].T;c,i=v[a:b],w[a:b]
        vr=c@x-i@z;vi=i@x+c@z
        if modulus is not None:vr,vi=vr%modulus,vi%modulus
        if vr or vi:mfail.append(j)
    ra=len(rhs);rm=len(o)-1
    assert ra==sum(S['A3'].values()) and rm==sum(S['metric'].values())
    compare=rhs if modulus is None else rhs%modulus
    assert rhs_nonzero==int(np.count_nonzero(np.any(compare!=0,axis=1))) or fail
    # The normalized three-form is nonzero. Doubling just the
    # numerator would fail on precisely its nonzero prescribed rows.
    return dict(
        literal_stage_sha256=sh(t),
        typed_omitted_rows=omitted,literal_routes_sha256=shs,
        typed_total_rows=sum(load(layout)['target_row_sizes'].values()),
        signed_operator_slots=len(keys),integer_bank_bound=bank_cap,integer_bank_denominator=den,
        integer_bank_CRT_product=str(M),split_primes=fields,
        operator_bank_receipt_sha256=bank_hash,operator_bank_reused=reused,
        weighted_literal_A3_rows=ra,weighted_literal_metric_rows=rm,
        nonzero_source_contraction_terms=terms,
        bounded_phase_memory=bounded_phase_memory,
        nonzero_normalization_rows=rhs_nonzero,scale_mutation_rejected=not fail and rhs_nonzero>0,
        literal_A3_failed_rows=fail[:32],literal_metric_failed_rows=mfail[:32],
        literal_nonzero_residual_rows=len(fail)+len(mfail),bank_seconds=midpoint-start,
        integer_application_seconds=time.monotonic()-midpoint,wall_seconds=time.monotonic()-start)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('kit','prior','template','layout','candidate','roots','out'):p.add_argument(k,type=Path)
    p.add_argument('--operator-cache',type=Path)
    verify(**vars(p.parse_args()))
