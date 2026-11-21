#!/usr/bin/env python3
"""Lift the normalized PBW30 selected equations at powers of one split prime."""
import argparse
import os
from pathlib import Path
import struct
import subprocess
import time

import numpy as np

from cache_frozen_flat30_literal_square import evaluate
from frozen_Maxwell_signed_limbs import decode_signed
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_sparse_rhs_replay import readv, writev


def invmod(A,p):
    n=len(A)
    assert A.shape==(n,n) and n*(p-1)**2<2**63
    U=np.column_stack((A,np.eye(n,dtype=np.int64))).astype(np.int64)%p
    for k in range(n):
        j=k+int(np.flatnonzero(U[k:,k])[0])
        U[[j,k]]=U[[k,j]]
        x=U[k]*pow(int(U[k,k]),-1,p)%p
        U[:,k:]=(U[:,k:]-U[:,k,None]*x[None,k:])%p
        U[k]=x
    I=np.eye(n,dtype=np.int64)
    assert np.array_equal(U[:,:n],I) and np.array_equal(A@U[:,n:]%p,I)
    return U[:,n:]


class Root:
    def __init__(self,p,literal,ref,factors,work,gpu_arithmetic=False):
        import torch
        self.p,self.work=p,work
        work.mkdir(exist_ok=True)
        self.report=load(ref.with_suffix('.json'))
        with literal.open('rb') as f:
            magic,m,n,k=struct.unpack('<8sQQQ',f.read(32))
            assert magic==b'FKRSIG01'
            z=np.fromfile(f,dtype=[('i','<u8'),('c','<i8')])
        assert len(z)==k and n==self.report['columns'] and m==self.report['rows']
        self.m,self.n=m,n
        self.rows=(z['i']%m).astype(np.int64)
        self.cols=(z['i']//m).astype(np.int64)
        self.values=z['c'].copy()
        self.conservative_signed_l1=k*max(map(abs,(int(self.values.min()),int(self.values.max()))))
        assert self.conservative_signed_l1*p<2**62
        with ref.open('rb') as f:
            b=struct.unpack('<8sIII',f.read(20))
            d=np.fromfile(f,dtype='<u2')
        assert b[:3]==(b'FKBAS001',p,n) and d.size==n*b[3]
        self.ids=np.array(self.report['independent_identity_rows'],dtype=np.int64)
        assert b[3]==len(self.ids) and b[3]*(p-1)**2<2**53
        self.matrix=d.reshape(n,b[3])
        assert np.array_equal(self.matrix[self.ids],np.eye(b[3],dtype=np.uint16))
        self.gpu_arithmetic=gpu_arithmetic
        self.centered_float32=gpu_arithmetic and b[3]*(p//2)**2<2**24
        if self.centered_float32:
            torch.backends.cuda.matmul.allow_tf32=False
            torch.set_float32_matmul_precision('highest')
            x=(self.matrix.astype(np.int32)+p//2)%p-p//2
            self.device=torch.as_tensor(x,dtype=torch.float32,device='cuda')
        else:
            self.device=torch.as_tensor(self.matrix.astype(np.float64),device='cuda')
        if gpu_arithmetic:
            self.grow,self.gcol,self.gval=(torch.as_tensor(x,device='cuda')
                for x in (self.rows,self.cols,self.values))
        self.trace=factors/'rhs.trace'
        self.plan=factors/'basis.plan'
        self.factor=factors/'compact.factor'
        self.sk=load(factors/'compact-factor-build.json')
        with self.plan.open('rb') as f:
            magic,p0,n0,r,c=struct.unpack('<8sIIII',f.read(24))
        assert (magic,p0,n0)==(b'FKPEEL01',p,n) and c==self.sk['columns']
        self.remap=n-r
        assert self.remap>=c

    def times(self,v):
        import torch
        if self.centered_float32:
            h=self.p//2
            z=torch.as_tensor((v+h)%self.p-h,dtype=torch.float32,device='cuda')
            return torch.remainder((self.device@z).to(torch.int64),self.p).cpu().numpy()
        z=torch.as_tensor(np.ascontiguousarray(v),dtype=torch.float64,device='cuda')
        return torch.remainder(self.device@z,self.p).to(torch.int64).cpu().numpy()

    def exact(self,y,max_modulus=None):
        if self.gpu_arithmetic and y.dtype!=object:
            import torch
            M=self.p if max_modulus is None else max_modulus
            assert self.conservative_signed_l1*M<2**62
            assert y.dtype==np.dtype('int64') and y.shape==(self.n,2)
            assert 0<=int(y.min())<=int(y.max())<M
            z=torch.as_tensor(np.ascontiguousarray(y),device='cuda')
            out=torch.zeros((self.m,2),device='cuda',dtype=torch.int64)
            out.index_add_(0,self.grow,self.gval[:,None]*z[self.gcol])
            return out.cpu().numpy()
        out=np.zeros((self.m,2),dtype=object if y.dtype==object else np.int64)
        for j in range(0,len(self.values),131072):
            z=slice(j,j+131072)
            np.add.at(out,self.rows[z],self.values[z,None]*y[self.cols[z]])
        return out

    def particular(self,replay,t,compact_solver=None,full_solver=None):
        p=self.p; w=self.work
        def call(*args):
            subprocess.run([str(replay),*map(str,args)],check=True,stdout=subprocess.DEVNULL)
        writev(w/'rhs',p,t%p)
        if full_solver is not None:
            assert compact_solver is None
            full_solver(w/'rhs',w/'raw')
        else:
            call('forward',self.trace,w/'rhs',w/'pivrhs',w/'tailrhs')
            call('sketch',self.sk['sketch_rows'],self.sk['seed'],w/'tailrhs',w/'sketchrhs')
            c=self.sk['columns'];r=self.sk['rank_lower_bound']
            if compact_solver is None:
                writev(w/'compact-free',p,np.zeros((c-r,2),dtype=np.int64))
                call('compact',self.factor,w/'sketchrhs',w/'compact-free',w/'compact-tail')
            else:
                compact_solver(w/'sketchrhs',w/'compact-tail')
            tail=readv(w/'compact-tail')[1]
            assert self.remap>=len(tail)
            writev(w/'free',p,np.vstack((tail,np.zeros((self.remap-len(tail),2),dtype=np.int64))))
            call('backward',self.plan,w/'pivrhs',w/'free',w/'raw')
        u=readv(w/'raw')[1].astype(np.int64)
        assert u.shape==(self.n,2)
        u=(u-self.times(u[self.ids]))%p
        assert not np.any(u[self.ids])
        return u


class Literal:
    def __init__(self,cache,source,pivot,p,i):
        self.p=p
        d=load(cache/'literal-square-operator.json'); nz=cache/'literal-square-operator.npz'
        assert sh(nz)==d['operator_sha256']
        P=load(pivot);self.ids=P['pivot_columns']
        assert d['literal_pivots_sha256']==sh(pivot)
        self.i=i
        self.inverses=[invmod(evaluate(cache,source[:,self.ids],p,t),p) for t in (i,p-i)]
        with np.load(nz) as a:
            self.ix=a['indices'];self.off=a['offsets'];self.den=a['denominators']
            self.rhs=a['rhs'].astype(object)*self.den.astype(object)[:,None]
            self.r,self.s=(decode_signed({k:a[f'{tag}_{k}'] for k in ('values','signed_limbs')
                                      if f'{tag}_{k}' in a}).astype(object) for tag in ('real','imag'))
        self.inverse_den=np.array([pow(int(d),-1,p) for d in self.den],dtype=np.int64)

    def exact(self,y):
        x=y[self.ix]
        z=np.empty_like(self.rhs,dtype=object)
        for j,(a,b) in enumerate(zip(self.off[:-1],self.off[1:],strict=True)):
            r,s=self.r[a:b],self.s[a:b]
            u,v=x[a:b,0],x[a:b,1]
            z[j,0]=r@u-s@v
            z[j,1]=s@u+r@v
        return z

    def solve(self,residual):
        p,i=self.p,self.i
        t=(residual%p).astype(np.int64)*self.inverse_den[:,None]%p
        x,y=(inv@((t[:,0]+s*t[:,1])%p)%p for inv,s in zip(self.inverses,(i,p-i),strict=True))
        return np.column_stack(((x+y)*pow(2,-1,p)%p,(x-y)*pow(2*i,-1,p)%p))


def lift(root,prior,factors,replay,out,digits,prime=16381,resume_from=None,gpu_root_arithmetic=False):
    assert digits>=1
    out.mkdir(parents=True,exist_ok=True)
    assert not (out/'digit-0001.npy').exists()
    ref=root/f'p{prime}'
    source=ref/'fixed'
    assert load(source/'band-stage.json')['prior_sha256']==sh(prior/'stage.npz')
    R,y,receipt=packet(source/'gaussian')
    p=R['prime'];assert p==prime
    imag=next(i for i in range(p) if i*i%p==p-1)
    signed=root/'gaussian-inputs/signed'
    J=load(signed/'layout.json')
    tokens=J['leading_source_anchor_cases']
    V=[]
    for w in tokens:
        n=w['name']; f=signed/w['signed_coo']
        assert sh(f)==w['signed_sha256']
        V.append(Root(p,f,ref/(n+'.basis.bin'),factors/n,out/n,gpu_root_arithmetic))
    early=root/'gaussian-inputs/earlier'
    ef=early/'exact-leading-sources.npz'
    assert sh(ef)==load(early/'exact-leading-sources.json')['source_sha256']
    E=np.load(ef)['X']; h,k=E.shape
    assert max(abs(int(E.min())),abs(int(E.max())))*p*k<2**63
    E=E.astype(np.int64)
    P=root/'common-pivots.json'
    assert R['common_pivots_sha256']==sh(P)
    O=np.load(source/'operands.npz')['X']
    assert O.shape[0]==h+sum(a.n for a in V) and O.shape[1]==k+sum(len(a.ids) for a in V)
    assert np.array_equal(E%p,O[:h,:k])
    A=Literal(root/'fixed-square-cache',O,P,p,imag)
    n=O.shape[1]
    free=np.ones(n,dtype=bool);free[A.ids]=False
    bounds=np.cumsum([h,*[v.n for v in V]])
    pos=np.cumsum([k,*[len(v.ids) for v in V]])
    xx=y['coefficients'].astype(np.int64)
    init=[y['weighted_source'][a:b].astype(np.int64) for a,b in zip(bounds[:-1],bounds[1:],strict=True)]
    assert all(np.array_equal(v0[v.ids],xx[a:b]) for v,v0,a,b in zip(V,init,pos[:-1],pos[1:],strict=True))
    assert not np.any(xx[free])
    def make(v,vectors):return np.vstack((E@v,*vectors))
    def residual(raw,v):
        return [-w.exact(z) for w,z in zip(V,raw,strict=True)],-A.exact(make(v,raw))
    def divide(z):
        assert not np.any(z%p),'actual signed equations fail at this prime-power digit'
        return z//p
    cfg=dict(prime=p,anchor_receipt_sha256=receipt,literal_stage_sha256=sh(source/'band-stage.json'),
             signed_layout_sha256=sh(signed/'layout.json'),earlier_sha256=sh(ef),
             factor_sha256={w['name']:sh(v.factor) for w,v in zip(tokens,V,strict=True)},
             trace_sha256={w['name']:sh(v.trace) for w,v in zip(tokens,V,strict=True)})
    runs=[]
    def mark(j):
        tmp=out/'prime-power-status.json.tmp'
        put(tmp,dict(**cfg,digits_verified=j,modulus_bits=(p**j).bit_length(),
            verified_all_signed_root_rows=sum(v.m for v in V),verified_literal_pivot_rows=len(A.rhs),
            gpu_root_integer_residuals=gpu_root_arithmetic,
            centered_float32_root_basis=[w['name'] for w,v in zip(tokens,V,strict=True) if v.centered_float32],
            digits=runs,characteristic_zero_claim=False))
        os.replace(tmp,out/'prime-power-status.json')
    def save(j,c,raw,t):
        f=out/f'digit-{j:04d}.npy'; temp=out/'next-digit.tmp'
        with temp.open('wb') as u:np.save(u,np.vstack((c,*raw)).astype('<u2'))
        os.replace(temp,f)
        runs.append(dict(digit=j,seconds=t,digit_sha256=sh(f)))
        mark(j)
        print('verified prime-power digit',j,'wall',round(t,4),flush=True)
    begin=1
    if resume_from is None:
        r0,t0=residual(init,xx[:k])
        r=[divide(t) for t in r0];b=divide(t0+A.rhs)
        save(1,xx[:k],init,0)
    else:
        old=load(resume_from/'prime-power-status.json')
        assert all(old[key]==val for key,val in cfg.items())
        begin=old['digits_verified']
        assert 1<=begin<digits
        runs=old['digits']
        assert [v['digit'] for v in runs]==list(range(1,begin+1))
        u=np.zeros((k+sum(v.n for v in V),2),dtype=object)
        for item in reversed(runs):
            j=item['digit'];f=resume_from/f'digit-{j:04d}.npy'
            assert sh(f)==item['digit_sha256']
            z=np.load(f)
            assert z.dtype==np.uint16 and z.shape==u.shape and z.max()<p
            if j==1:assert np.array_equal(z,np.vstack((xx[:k],*init)))
            u*=p;u+=z
            os.link(f,out/f.name)
        coeff=np.vstack((u[:k],*[u[a-h+k:b-h+k][v.ids]
                                  for v,a,b in zip(V,bounds[:-1],bounds[1:],strict=True)]))
        assert not np.any(coeff[free])
        raw=[u[a-h+k:b-h+k] for a,b in zip(bounds[:-1],bounds[1:],strict=True)]
        rr,bb=residual(raw,u[:k])
        D=p**begin
        res=bb+A.rhs
        assert not np.any(res%D) and all(not np.any(z%D) for z in rr)
        r=[(z//D).astype(np.int64) for z in rr];b=res//D
        mark(begin)
        print('resumed after direct integer verification of',begin,'digits',flush=True)
    for j in range(begin+1,digits+1):
        t=time.monotonic()
        U=[v.particular(replay,rhs) for v,rhs in zip(V,r,strict=True)]
        u=make(np.zeros((k,2),dtype=np.int64),U)
        coeff=np.zeros((n,2),dtype=np.int64);coeff[A.ids]=A.solve(b-A.exact(u))
        raw=[(z+v.times(coeff[l:h]))%p for z,v,l,h in zip(U,V,pos[:-1],pos[1:],strict=True)]
        assert all(np.array_equal(z[v.ids],coeff[l:h]) for z,v,l,h in zip(raw,V,pos[:-1],pos[1:],strict=True))
        rr,bb=residual(raw,coeff[:k])
        r=[divide(x+y) for x,y in zip(r,rr,strict=True)];b=divide(b+bb)
        save(j,coeff[:k],raw,time.monotonic()-t)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','prior','factors','replay','out'):p.add_argument(k,type=Path)
    p.add_argument('--digits',type=int,required=True)
    p.add_argument('--prime',type=int,default=16381)
    p.add_argument('--resume-from',type=Path)
    p.add_argument('--gpu-root-arithmetic',action='store_true')
    lift(**vars(p.parse_args()))
