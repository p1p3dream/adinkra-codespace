#!/usr/bin/env python3
"""Independently check all quartic PBW28 literal rows at a small prime power."""

import argparse
import math
from pathlib import Path
import time

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_rational_factored import load_or_build_bank
from verify_frozen_flat30_rational_literal import literal_bound, typed_lower_zero


def assemble(anchor, checkpoint, digits, key):
    p=checkpoint/'prime-power-status.json'
    S=load(p);prime=S['prime']
    assert prime==257 and 1<=digits<=min(6,S['digits_verified'])
    assert S['source_coordinates_sha256']==sh(key)
    mod=prime**digits
    a=anchor/'exact-leading-sources.npz'
    assert sh(a)==S['earlier_basis_sha256']
    with np.load(a) as f:
        n,k=f['X'].shape
        E=f['X'].astype(np.int64)
        keys=np.fromfile(key,dtype='<u4').reshape(-1,3)
        assert np.array_equal(keys[:n],f['source_keys'])
    assert int(np.abs(E).max())*k*(prime-1)<2**62 and mod*prime<2**62
    W=np.zeros((len(keys),2),dtype=np.int64)
    evidence=[]
    for j in range(digits,0,-1):
        r=S['digits'][j-1]; assert r['digit']==j
        f=checkpoint/f'digit-{j:04d}.npy'
        assert sh(f)==r['sha256']
        Y=np.load(f).astype(np.int64)
        assert Y.shape==(k+len(keys)-n,2) and Y.min()>=0 and Y.max()<prime
        W[:n]=(W[:n]*prime+(E@Y[:k])%mod)%mod
        W[n:]=(W[n:]*prime+Y[k:])%mod
        evidence.append(r['sha256'])
    return W,mod,evidence


def multiply(a,b,p):
    import torch
    if (p-1)**2<2**62:
        return torch.remainder(a*b,p)
    width=max(1,min(20,60-p.bit_length()))
    base=1<<width
    assert 2*(p-1)*base<2**62
    x=torch.zeros_like(a)
    for shift in range(((p-1).bit_length()-1)//width*width,-1,-width):
        x=torch.remainder(x*base+a*((b>>shift)&(base-1)),p)
    return x


def product(c,i,x,z,p):
    return (multiply(c,x,p)-multiply(i,z,p))%p,(multiply(i,x,p)+multiply(c,z,p))%p


def run(anchor,checkpoint,prior,template,out,digits,operator_cache):
    import torch
    start=time.monotonic()
    out.mkdir(parents=True,exist_ok=True)
    layout=anchor/'layout.json'; S=load(template/'band-stage.json')
    assert S['anchor_sha256']==sh(layout) and S['prior_sha256']==sh(prior/'stage.npz')
    assert S['literal_pivots_sha256'] is None
    k=template/'source-keys.u32'
    W,m,digests=assemble(anchor,checkpoint,digits,k)
    assert S['output_sha256']=={name:sh(template/name) for name in S['output_sha256']}
    with np.load(template/'operands.npz') as f:
        U={name:f[name] for name in ('V3','V3_den','A3_by_word','A3_by_word_valid','rhs')}
    zero=typed_lower_zero(template,layout)
    B=literal_bound(prior,template,U,1,0)
    a3den,metricden,cap=(int(B[x]) for x in ('A3_denominator','metric_denominator','maximum_operator_l1'))
    assert math.gcd(m,a3den*metricden)==1
    q=template/'routes.sha256'
    hashes={Path(n).name:h for h,n in (l.split(maxsplit=1) for l in q.read_text().splitlines())}
    assert hashes=={n:sh(template/n) for n in ('A3-routes.bin','A3-route-offsets.u64')}
    off=np.fromfile(template/'A3-route-offsets.u64',dtype='<u8').astype(np.int64)
    routes=np.memmap(template/'A3-routes.bin',mode='r',dtype='<i4',shape=(int(off[-1]),3))
    bank,cache_hash,reused=load_or_build_bank(operator_cache,prior,template,U,off,routes,cap,a3den,hashes)
    codes,re,im,stride,fields,M=bank
    K,C,I=(torch.as_tensor(np.ascontiguousarray(x),dtype=torch.int64,device='cuda')
        for x in (codes,re%m,im%m))
    X=torch.as_tensor(W,dtype=torch.int64,device='cuda')
    bank_ready=time.monotonic()
    v=U['A3_by_word']; valid=U['A3_by_word_valid']
    assert len(v)==len(off)-1 and v.shape[:2]==valid.shape
    r=v[:,:,1][valid]; A=len(U['rhs'])
    assert np.array_equal(np.sort(r),np.arange(A))  # Every literal row has one word owner.
    assert int(np.diff(off).max(initial=0))*(m-1)<2**62
    coeff=np.zeros((9,2),dtype=np.int64)
    for q0 in range(1,5):
        s=((-1)**((q0-1)//2))*4096**(q0-1)
        elem=(s,0) if q0%2 else (0,s)
        coeff[4+q0]=elem;coeff[4-q0]=-np.array(elem)
    coeff=torch.as_tensor(coeff%m,device='cuda')
    Y=torch.zeros((A,2),dtype=torch.int64,device='cuda')
    w0=0
    while w0+1<len(off):
        w1=min(len(off)-1,max(w0+1,int(np.searchsorted(off,off[w0]+1_048_576,'right'))-1))
        a,b=off[w0],off[w1]; n=int(b-a)
        d=torch.as_tensor(np.array(routes[a:b],dtype=np.int64),device='cuda')
        if n:
            word=torch.repeat_interleave(torch.arange(w1-w0,device='cuda'),
                torch.as_tensor(np.diff(off[w0:w1+1]),device='cuda'),output_size=n)
            assert d[:,0].min().item()>=0 and d[:,0].max().item()<stride
            assert d[:,1].min().item()>=0 and d[:,1].max().item()<len(W)
            assert d[:,2].min().item()>=-4 and d[:,2].max().item()<=4
            z=coeff[4+d[:,2]]
            t=X[d[:,1]]
            sr,si=product(z[:,0],z[:,1],t[:,0],t[:,1],m)
            for j in np.flatnonzero(valid[w0:w1].any(axis=0)):
                plausible=torch.as_tensor(valid[w0:w1,j],device='cuda')[word]
                V=torch.as_tensor(v[w0:w1,j,:].astype(np.int64),device='cuda')
                label=V[word[plausible]]
                target=label[:,0]*stride+d[plausible,0]
                loc=torch.searchsorted(K,target)
                assert torch.equal(K[loc],target)
                ur,ui=product(C[loc],I[loc],sr[plausible],si[plausible],m)
                Y.index_add_(0,label[:,1],torch.stack((ur,ui),dim=1))
        w0=w1
    rhs=np.asarray(U['rhs']%m,dtype=np.int64)
    assert (m-1)*(a3den%m)<2**62 or (m-1)**2>=2**62
    R=torch.as_tensor(rhs,device='cuda')
    want=multiply(torch.full_like(R,a3den%m),R,m)
    fa=torch.nonzero(torch.any(Y%m!=want,dim=1)).reshape(-1).cpu().tolist()
    with np.load(template/'metric-gauge.npz') as f:
        ptr=f['offsets']; ids=f['indices']
        rg=f['real']; ig=f['imag']
        assert int(f['denominator'])==metricden
    count=np.diff(ptr); N=len(count)
    assert int(count.max(initial=0))*(m-1)<2**62
    outm=torch.zeros((N,2),dtype=torch.int64,device='cuda')
    ix=np.repeat(np.arange(N,dtype=np.int64),count)
    for j in range(0,len(ix),1_048_576):
        sl=slice(j,j+1_048_576)
        rows,c,i,g=(torch.as_tensor(np.asarray(x,dtype=np.int64),device='cuda')
            for x in (ix[sl],rg[sl]%m,ig[sl]%m,ids[sl]))
        v=X[g]
        rr,ii=product(c,i,v[:,0],v[:,1],m)
        outm.index_add_(0,rows,torch.stack((rr,ii),dim=1))
    fm=torch.nonzero(torch.any(outm%m!=0,dim=1)).reshape(-1).cpu().tolist()
    assert sum(load(layout)['target_row_sizes'].values())==621944
    assert N+A==532482
    put(out/'full-power-cuda.json',dict(digits=digits,modulus=m,prime=257,digit_sha256=digests,
        row_count=621944,A3_rows=A,metric_rows=N,typed_omitted_rows=621944-N-A,
        omitted_degree_proof=zero,full_literal_residuals_zero=not(fa or fm),
        A3_nonzero=len(fa),metric_nonzero=len(fm),first_A3_failures=fa[:64],first_metric_failures=fm[:64],
        characteristic_zero_claim=False,operator_CRT_product=M,operator_fields=fields,
        operator_cache_sha256=cache_hash,operator_cache_reused=reused,route_packet_sha256=sh(q),
        checked_layout_sha256=sh(layout),literal_apply_wall_seconds=time.monotonic()-bank_ready,
        wall_seconds=time.monotonic()-start))
    print('full quartic CUDA replay',digits,'digits; residual rows',len(fa)+len(fm),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key in ('anchor','checkpoint','prior','template','out','operator_cache'):
        a.add_argument(key,type=Path)
    a.add_argument('--digits',type=int,default=2)
    run(**vars(a.parse_args()))
