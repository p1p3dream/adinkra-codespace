"""Build the immutable exact Gaussian A3 bank once on the GPU."""
from itertools import combinations
import time

import numpy as np
import torch


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y,strict=True))


def convert(x):
    return tuple(torch.from_numpy(np.array(x[...,i],dtype=np.int64,copy=True)).cuda() for i in (0,1))


def transpose(z):
    return tuple(x.transpose(-2,-1).contiguous() for x in z)


def reshape(z,*s):
    return tuple(x.reshape(*s) for x in z)


def widen(z):
    return tuple(x.double() for x in z)


def maximum(z):
    return int((z[0].abs()+z[1].abs()).amax().item())


def exterior(inv,k):
    assert maximum(inv)<=32
    ix=torch.as_tensor(np.array(list(combinations(range(32),k)),np.int64),device='cuda')
    L=[[],[]]
    for first in range(0,len(ix),256):
        J=ix[first:first+256]
        def x(a,b):
            return tuple(u[J[None,:,a],ix[:,None,b]] for u in inv)
        z=sub(mul(x(0,0),x(1,1)),mul(x(0,1),x(1,0)))
        if k==3:
            z=add(mul(z,x(2,2)),sub(mul(x(0,2),sub(mul(x(1,0),x(2,1)),mul(x(1,1),x(2,0)))),
                                   mul(x(1,2),sub(mul(x(0,0),x(2,1)),mul(x(0,1),x(2,0))))))
        for a,b in zip(L,z,strict=True):
            a.append(b.double())
    return tuple(torch.cat(a,dim=1) for a in L)


def gauss_dot(A,B,checked,tag,batch=False):
    a,b=A
    c,d=B
    assert a.dtype==b.dtype==c.dtype==d.dtype==torch.float64
    # Measure the L1 row sums after proving their arithmetic is exact too.
    assert a.shape[-1]*maximum(A)<2**53
    size=int((a.abs()+b.abs()).sum(dim=-1).amax().item())*maximum(B)
    assert size<2**53,(tag,size)
    m=torch.bmm if batch else torch.mm
    R=m(a,c)-m(b,d)
    I=m(a,d)+m(b,c)
    checked[tag]=max(checked.get(tag,0),size)
    return R,I


def build(stage,weights,bank):
    when=time.monotonic()
    d=int(stage['div'])
    dv=int(weights['V3I_div'])
    used={}
    S=convert(stage['S_inv'])
    H=widen(transpose(convert(stage['H'])))
    V=weights['V3I'].astype(np.int64)
    W3=exterior(S,3); W2=exterior(S,2)
    raw=np.memmap(bank/'cube-raw.i16',dtype='<i2',mode='r',shape=(165,320,4960))
    linear=np.fromfile(bank/'linear-raw.i32',dtype='<i4').reshape(165,320,32,2)
    scale=np.fromfile(bank/'scale-raw.i32',dtype='<i4').reshape(165,497,2)
    n0,n1=320*4960,320*(4960+32)
    R,I=(torch.empty((165,n1+497),device='cuda',dtype=torch.int64) for _ in range(2))
    r=gauss_dot(reshape(widen(convert(linear)),165*320,32),widen(transpose(S)),used,'first derivative spin')
    r=gauss_dot(tuple(v.expand(165,-1,-1) for v in H),reshape(r,165,320,32),used,'first derivative frame',True)
    assert maximum(r)*(2*d*d)<2**63
    for X,A in zip((R,I),r,strict=True):
        X[:,n0:n1]=A.reshape(165,-1).to(torch.int64)*(2*d*d)
    del r
    r=gauss_dot(widen(convert(scale[:,:-1])),W2,used,'scale derivative')
    f=convert(scale[:,-1])
    assert maximum(r)*(2*d)<2**63 and maximum(f)*(d**3)<2**63
    for X,A,B in zip((R,I),r,f,strict=True):
        X[:,n1:-1]=A.to(torch.int64)*(2*d)
        X[:,-1]=B*(d**3)
    del r,W2
    for j in range(0,165,11):
        t=torch.from_numpy(np.array(raw[j:j+11],copy=True)).cuda().reshape(-1,4960).double()
        # Real Cartesian cubic bank: just two exact real products.
        assert 4960*int(t.abs().amax().item())<2**53
        size=int(t.abs().sum(dim=1).max().item())*maximum(W3)
        assert size<2**53
        used['cubic spin exterior']=max(used.get('cubic spin exterior',0),size)
        F=(t@W3[0],t@W3[1])
        b=len(t)//320
        F=gauss_dot(tuple(v.expand(b,-1,-1) for v in H),reshape(F,b,320,4960),used,'cubic frame',True)
        assert maximum(F)*4<2**63
        for X,A in zip((R,I),F,strict=True):
            X[j:j+b,:n0]=A.reshape(b,-1).to(torch.int64)*4
        del t,F
    del W3
    # The common denominator can push numerator sizes above binary64's
    # integer range here. Use the sparse form rows with signed int64.
    layout=[np.flatnonzero(np.any(r,axis=1)) for r in V]
    depth=max(map(len,layout))
    index=np.zeros((depth,len(V)),dtype=np.int64)
    weight=np.zeros((2,depth,len(V),1),dtype=np.int64)
    for j,k in enumerate(layout):
        index[:len(k),j]=k
        weight[:,:len(k),j,0]=V[j,k].T
    idx=torch.from_numpy(index).cuda()
    wr,wi=torch.from_numpy(weight).cuda().unbind()
    form_l1=int(np.abs(V).sum(axis=(1,2)).max())
    for j in range(0,R.shape[1],32768):
        r,s=R[:,j:j+32768],I[:,j:j+32768]
        cap=form_l1*maximum((r,s))
        assert cap<2**63
        used['Cartan form int64']=max(used.get('Cartan form int64',0),cap)
        x,y=torch.zeros_like(r),torch.zeros_like(s)
        for k in range(depth):
            a,b=r[idx[k]],s[idx[k]]
            x.add_(a*wr[k]-b*wi[k])
            y.add_(a*wi[k]+b*wr[k])
        r[:],s[:]=x,y
    torch.cuda.synchronize()
    torch.cuda.empty_cache()
    report=dict(denominator=4*d**3*dv,exact_accumulation_bounds=used,
                elapsed_seconds=time.monotonic()-when)
    print('exact Gaussian bank',report,flush=True)
    return (R,I),report
