#!/usr/bin/env python3
"""Independently substitute a restored field basis into all signed root rows."""

import argparse
from pathlib import Path
import struct
import time

import numpy as np

from run_frozen_flat_top_leading import put,sh


def run(signed,basis,out,batch_rows=8192):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device

    start=time.monotonic()
    with signed.open('rb') as f:
        magic,m,n,k=struct.unpack('<8sQQQ',f.read(32))
    assert magic==b'FKRSIG01' and signed.stat().st_size==32+16*k
    with basis.open('rb') as f:
        magic,p,rows,w=struct.unpack('<8sIII',f.read(20))
    assert magic==b'FKBAS001' and rows==n and p==257
    assert basis.stat().st_size==20+2*n*w
    C=np.memmap(signed,mode='r',offset=32,dtype=[('id','<u8'),('val','<i8')],shape=k)
    idx=C['id']
    assert np.all(idx[1:]>idx[:-1]) and idx[-1]<m*n
    v=C['val']%p
    target=(idx%m).astype(np.int64)
    source=(idx//m).astype(np.int64)
    good=v!=0
    rr=target[good]; cc=source[good]; vv=v[good]
    t=np.argsort(rr,kind='stable')
    rr,cc,vv=rr[t],cc[t],vv[t]
    ptr=np.r_[0,np.cumsum(np.bincount(rr,minlength=m))]
    max_terms=int(np.diff(ptr).max(initial=0))
    half=p//2
    assert max_terms*half**2<2**24
    dev=Device(p,16)
    src=np.memmap(basis,mode='r',offset=20,dtype='<u2',shape=(n,w))
    X=torch.empty((n,w),dtype=torch.float32,device='cuda')
    for j in range(0,n,8192):
        U=src[j:j+8192]
        assert U.max(initial=0)<p
        X[j:j+len(U)]=dev.center(dev.data(U.astype(np.int16)).to(torch.int32)).to(torch.float32)
    u=dev.data(cc)
    a=dev.data((vv+half)%p-half).to(torch.float32)
    torch.cuda.synchronize()
    before=time.monotonic()
    def fold(i,j):
        s,z=int(ptr[i]),int(ptr[j])
        mat=torch.sparse_csr_tensor(dev.data(ptr[i:j+1]-s),u[s:z],a[s:z],
            size=(j-i,n),device='cuda')
        return torch.remainder(torch.sparse.mm(mat,X).to(torch.int64),p)
    bad=torch.zeros((),dtype=torch.int64,device='cuda')
    for i in range(0,m,batch_rows):
        Y=fold(i,min(m,i+batch_rows))
        bad+=torch.count_nonzero(Y)
    failures=int(bad.item())
    assert failures==0
    after=time.monotonic()
    # An exact one-coordinate perturbation changes a selected independent
    # residual by precisely the original signed coefficient reduced mod p.
    j=len(rr)//2
    row,col,val=int(rr[j]),int(cc[j]),int(vv[j])
    old=X[col,0].clone()
    X[col,0]=dev.center(old.to(torch.int32)+1).to(torch.float32)
    Y=fold(row,row+1).cpu().numpy()[0]
    X[col,0]=old
    assert Y[0]==val and not np.any(Y[1:])
    put(out,dict(prime=p,original_rows=m,columns=n,basis_width=w,bound=max_terms*half**2,
        signed_entries=k,entries_after_reduction=len(rr),residual_components=m*w,
        nonzero_residuals=failures,mutation=dict(row=row,column=col,observed=int(Y[0])),
        root_packet_sha256=sh(signed),basis_sha256=sh(basis),
        verification_cuda_wall_seconds=after-before,wall_seconds=time.monotonic()-start))
    print(f'checked {m*w:,} root residuals and exact one-coordinate mutation',flush=True)


if __name__=='__main__':
    g=argparse.ArgumentParser(description=__doc__)
    for k in ('signed','basis','out'):g.add_argument(k,type=Path)
    g.add_argument('--batch-rows',type=int,default=8192)
    run(**vars(g.parse_args()))
