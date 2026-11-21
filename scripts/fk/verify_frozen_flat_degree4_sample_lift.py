#!/usr/bin/env python3
"""Check a sampled quartic source solution against the complete literal layout."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from frozen_flat_literal_dense_field import verify
from run_frozen_flat_degree4_sample import span
from run_frozen_flat_top_bands import gpu, stage
from run_frozen_flat_top_leading import load, put, sh


def run(fixtures,anchor,earlier,signed,root,prior,compiler,sample,out,fixed_pivots=None):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device

    out.mkdir(parents=True,exist_ok=True)
    result=out/'checked-field-lift.json'
    pivot_sha=sh(fixed_pivots) if fixed_pivots is not None else None
    if result.is_file():
        rec=load(result)
        assert rec['sample_sha256']==sh(sample/'sample-result.json')
        assert rec.get('fixed_pivots_sha256')==pivot_sha
        return
    S=load(sample/'sample-result.json')
    assert S['independent_direct_cuda_control']['all_entries_match']
    assert S['source_momentum_degree']==4 and S['prime'] in (257,269)
    assert root.resolve()==Path(S['source_root_basis_directory'])
    root=root.resolve()
    assert root.parent==signed.resolve().parent
    assert S['source_root_result_sha256']==sh(root/'root-result.json')
    p,i=S['prime'],S['imag']
    smallest=next(j for j in range(1,p) if j*j%p==p-1)
    assert i in (smallest,p-smallest)
    imag_sign=1 if i==smallest else -1
    n,m=S['columns'],S['literal_sample_rows']
    r=S['ranks']['coeff']['rank']
    assert S['ranks']['augmented']['rank']==r
    a=sample/'augmented.u16c'
    assert S['input_sha256']['augmented']==sh(a)
    columns=np.arange(n)
    N=n
    # Reduce the dense packet to a fixed source span for conjugate lifts.
    # The selected Gaussian coordinates must agree in both embeddings.
    import os
    b=out/a.name
    if fixed_pivots is None:
        if not b.exists():os.link(a,b)
        assert sh(a)==sh(b)
    else:
        P=load(fixed_pivots)
        assert P['prime']==p and P['sample_shape']==[m,n] and P['rank']==r
        assert P['sampled_rows_sha256']==S['input_sha256']['plan']
        assert P['source_blocks']==S['source_blocks'] and P['independent_minor_replay']
        columns=np.asarray(P['pivot_columns'])
        N=len(columns)
        assert N==r and columns.tolist()==sorted(set(columns)) and 0<=columns[0]<=columns[-1]<n
        U=np.memmap(a,mode='r',dtype='<u2',shape=(n+1,m))
        tmp=b.with_suffix('.tmp')
        with tmp.open('wb') as f:
            for j in range(0,N,24):U[columns[j:j+24]].tofile(f)
            U[-1].tofile(f)
        os.replace(tmp,b)
    put(out/'dense-inputs.json',dict(prime=p,columns=N,rows=m,files={b.name:sh(b)}))
    v=out/'literal-kernel.bin'
    x=subprocess.check_output([str((root/'dense-kernel').resolve()),str(m),str(N+1),
                               str(r),str(b),str(v)])
    put(out/'literal-kernel.json',json.loads(x))
    verify(out)
    coeff=np.asarray(load(out/'dense-witness.json')['coefficients'],dtype=np.int64)
    assert coeff.shape==(N,)
    z=np.zeros(n,dtype=np.int64)
    z[columns]=coeff
    blocks,evidence=span(earlier,signed,root,p)
    assert evidence==S['source_blocks']
    dev=Device(p,i)
    k0=0;y=[];coords=[]
    for keys,X in blocks:
        k=X.shape[1]
        assert k*dev.m**2<2**24
        w=dev.center(dev.data(z[k0:k0+k])).to(torch.float32)
        k0+=k
        val=np.empty(len(keys),dtype=np.uint16)
        for j in range(0,len(keys),8192):
            U=dev.center(dev.data(X[j:j+8192].astype(np.int16)).to(torch.int32)).to(torch.float32)
            dst=torch.remainder((U@w).to(torch.int64),p).cpu().numpy()
            val[j:j+len(dst)]=dst
        live=val!=0
        y.append(val[live]);coords.append(keys[live])
    assert k0==n
    f=out/'weighted-source.npz'
    np.savez_compressed(f,source_keys=np.concatenate(coords),X=np.concatenate(y)[:,None])
    q=out/'complete'
    H=load(anchor/'layout.json')['target_row_sizes']
    lo=[min(int(k.removeprefix(tag)) for k in H if k.startswith(tag)) for tag in ('A','Metric')]
    stage(fixtures,anchor,prior/'stage.npz',q,*lo,test_source=f,field_source=p)
    subprocess.run([str(compiler.resolve()),str(q)],check=True)
    with np.load(q/'metric-gauge.npz') as G:
        metric_bound=int(np.diff(G['offsets']).max(initial=0))*dev.m**2+dev.m
    gpu(prior,q,p,imag_sign=imag_sign,gpu_metric_rows=metric_bound<2**24,raw_field_output=True)
    F=load(q/'band-device.json')
    h=load(q/'band-stage.json')
    assert h['complete_literal_layout'] and h['source_sha256']==sh(f)
    assert F['input_sha256']==sh(q/'band-stage.json') and F['imag']==i
    B=q/f'band-mod{p}.npz'; assert F['output_sha256']==sh(B)
    with np.load(B) as O, np.load(q/'operands.npz') as W:
        rhs=W['rhs']; A=O['A3'][:,0]; M=O['metric'][:,0]
        ar=np.flatnonzero(A!=(rhs[:,0]+i*rhs[:,1])%p)
        mr=np.flatnonzero(M)
    assert len(A)+len(M)==sum(H.values())==621944
    ok=not (len(ar) or len(mr))
    put(out/'checked-field-lift.json',dict(prime=p,imag=i,sample_sha256=sh(sample/'sample-result.json'),
        fixed_pivots_sha256=pivot_sha,
        weighted_source_sha256=sh(f),literal_rows=len(A)+len(M),
        nonzero_threeform_residuals=len(ar),nonzero_metric_residuals=len(mr),
        first_threeform_failures=ar[:64].tolist(),first_metric_failures=mr[:64].tolist(),
        complete_finite_field_lift=ok,characteristic_zero_claim=False,
        device_receipt_sha256=sh(q/'band-device.json')))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixtures','anchor','earlier','signed','root','prior','compiler','sample','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--fixed-pivots',type=Path)
    run(**vars(p.parse_args()))
