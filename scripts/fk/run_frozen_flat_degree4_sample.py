#!/usr/bin/env python3
"""Exact sampled literal comparison on the complete PBW28 quartic source."""

import argparse
import fcntl
import json
import os
import struct
import subprocess
import time
from pathlib import Path

import numpy as np

from run_frozen_flat_top_bands import gpu, stage
from run_frozen_flat_top_leading import load, put, sh


def span(earlier, signed, root, prime):
    a=earlier/'merged-source.npz'
    b=load(a.with_suffix('.json'))
    assert b['prime']==prime and sh(a)==b['source_sha256']
    with np.load(a) as x:
        blocks=[(x['source_keys'],x['X'])]
    receipts=[dict(name='through-three',source_sha256=b['source_sha256'],width=b['columns'])]
    if signed is None: return blocks,receipts
    q=load(signed/'layout.json')
    z=load(root/'root-result.json')
    assert z['prime']==prime and z['signed_layout_sha256']==sh(signed/'layout.json')
    assert z['source_momentum_degree']==4
    for v in q['leading_source_anchor_cases']:
        n=v['name']
        bin=root/(n+'.basis.bin')
        rep=root/(n+'.basis.json')
        f=load(rep)
        assert z['root_bases'][n]['basis_sha256']==f['basis_sha256']==sh(bin)
        assert f['nonzero_original_residuals']==0 and f['prime']==prime
        assert f['stage257_sha256']==v['sha256']
        assert sh(signed/v['signed_coo'])==v['signed_sha256']
        coords=signed/(n+'-coordinates.bin')
        assert sh(coords)==v['source_coordinates_sha256']
        m,k=v['columns'],v['independent_Hom_dimension']
        with bin.open('rb') as rd:
            assert struct.unpack('<8sIII',rd.read(20))==(b'FKBAS001',prime,m,k)
        assert bin.stat().st_size==20+2*m*k
        data=np.memmap(bin,mode='r',dtype='<u2',offset=20,shape=(m,k))
        piv=f['independent_identity_rows']
        assert len(piv)==k and np.array_equal(data[piv],np.eye(k,dtype=np.uint16))
        key=np.column_stack((np.fromfile(coords,dtype='<u4').reshape(m,2),
            np.full(m,int(v['scalar']),dtype=np.uint32)))
        blocks.append((key,data))
        receipts.append(dict(name=n,source_sha256=sh(bin),width=k))
    return blocks,receipts


def sampling_plan(out,anchor,old,amin,mmin,limit):
    y=load(anchor/'layout.json'); g=load(old/'fit/band-stage.json')
    with np.load(anchor/'flat-top-layout.npz') as L:
        al=[k for k in (f'A{r}' for r in range(32,amin-1,-2)) if k in L]
        ml=[k for k in (f'Metric{r}' for r in range(32,mmin-1,-2)) if k in L]
        q={k:len(L[k]) for k in (*ml,*al)}
        f0={**g['metric'],**g['A3']}
        order0=[*[k for k in ml if k in f0],*[k for k in al if k in f0]]
        assert all(q[k]==f0[k] for k in order0) and len(order0)==len(f0)
        start={}
        pos=0
        for k in (*ml,*al):
            start[k]=pos
            pos+=q[k]
        assert pos==sum(q.values())
        p0=np.cumsum([0,*[f0[k] for k in order0]])
        r=load(old/'audited-degree3.json')['minor']
        required=set()
        for z in r['rows']:
            i=int(np.searchsorted(p0,z,side='right'))-1
            required.add(start[order0[i]]+z-int(p0[i]))
        for k in al:
            rk='rhs_'+k
            if rk in L:
                required.update(start[k]+int(j) for j in np.flatnonzero(np.any(L[rk]!=0,axis=1)))
    rng=np.random.default_rng(286401)
    sample=set(required)
    levels={}
    for key,n in q.items():
        budget=min(n,max(512,int(limit*n/pos)))
        sample.update(start[key]+int(j) for j in rng.choice(n,budget,replace=False))
        levels[key]=sum(start[key]<=j<start[key]+n for j in sample)
    row=sorted(sample)
    plan=out/'planned-rows.json'
    put(plan,dict(original_shape=[pos,1],pivot_rows=row,
        metric_rows=sum(q[k] for k in ml),A3_rows=sum(q[k] for k in al),
        degree3_required_rows=len(required),sample_by_band=levels,
        exact_anchor_sha256=sh(anchor/'layout.json'),selection_is_literal_not_sketch=True))
    return plan,row


def form_operator(dev,C,geo,Q,n):
    import torch
    from run_frozen_Maxwell_weighted_gpu import phase_table

    off=np.fromfile(geo/'A3-route-offsets.u64',dtype='<u8')
    routes=np.memmap(geo/'A3-routes.bin',mode='r',dtype='<i4',shape=(int(off[-1]),3))
    xyz=Q['A3_by_word']; ok=Q['A3_by_word_valid']
    key=[]; forms=[]; ops=[]; phase=[]
    for j,(a,b) in enumerate(zip(off[:-1],off[1:],strict=True)):
        r=routes[a:b]
        if not len(r):continue
        for f,v in xyz[j,ok[j]]:
            key.append(int(v)*n+r[:,1].astype(np.int64))
            forms.append(np.full(len(r),f,dtype=np.int32))
            ops.append(r[:,0])
            phase.append(r[:,2])
    ids,fs,o,t=map(np.concatenate,(key,forms,ops,phase))
    # Integer addition is exact regardless of CUDA's order of reductions.
    assert len(ids)*(dev.p-1)**2 < 2**62
    ids,inv=torch.unique(dev.data(ids),sorted=True,return_inverse=True)
    s=C[dev.data(fs).long(),dev.data(o).long()].to(torch.int64)
    w=phase_table(dev)[4+dev.data(t).long()].to(torch.int64)
    y=torch.zeros(len(ids),device='cuda',dtype=torch.int64)
    y.index_add_(0,inv,s*w)
    mod=(y%dev.p).cpu().numpy()
    ks=ids.cpu().numpy()
    keep=mod!=0
    return ks[keep],mod[keep],len(routes)


def make_operator(prior,geo,prime,imag_sign=1):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device

    z=load(geo/'band-stage.json')
    assert z['prior_sha256']==sh(prior/'stage.npz')
    assert all(sh(geo/k)==v for k,v in z['output_sha256'].items())
    Q=np.load(geo/'operands.npz')
    Z=np.load(prior/'stage.npz')
    assert imag_sign in (-1,1)
    i=imag_sign*next(x for x in range(1,prime) if x*x%prime==prime-1)%prime
    d=Device(prime,i)
    C,_=d.matrix(prior,Z,prior)
    V=d.g(Q['V3'],int(Q['V3_den']))
    C=d.scalar(d.center(d.dot(V,C,C.shape[0]*d.m**2)))
    G=np.load(geo/'metric-gauge.npz')
    ptr=G['offsets']; m=len(ptr)-1
    n=int(z['metric_dims']['shape'][1])
    a,b,routes=form_operator(d,C,geo,Q,n)
    r=np.repeat(np.arange(m,dtype=np.int64),np.diff(ptr))
    x=(G['real']%prime+i*(G['imag']%prime))%prime
    x=x*pow(int(G['denominator']),-1,prime)%prime
    keys=np.r_[r*n+G['indices'],m*n+a]
    vals=np.r_[x,b]; live=vals!=0
    keys,vals=keys[live],vals[live]
    sort=np.argsort(keys)
    keys,vals=keys[sort],vals[sort]
    assert np.all(keys[1:]>keys[:-1])
    rhs=Q['rhs']
    assert len(rhs)==sum(z['A3'].values())
    rhs=np.r_[np.zeros(m,dtype=np.int64),(rhs[:,0]+i*rhs[:,1])%prime]
    return d,keys//n,keys%n,vals,rhs,routes


def split_csr(ptr,cap):
    starts=[];rows=[]
    for i,(a,b) in enumerate(zip(ptr[:-1],ptr[1:],strict=True)):
        z=range(int(a),int(b),cap)
        starts.extend(z)
        rows.extend([i]*len(z))
    return np.asarray([*starts,int(ptr[-1])],dtype=np.int64),np.asarray(rows,dtype=np.int64)


def apply_blocks(dev,rows,cols,vals,rhs,blocks,dest,tile=96,segmented=False):
    import torch

    n=sum(X.shape[1] for _,X in blocks)
    m=len(rhs);p=dev.p;h=dev.m
    coef=np.memmap(dest/'coeff.u16c',mode='w+',dtype='<u2',shape=(n,m))
    p0=k0=0; cstats=[]
    for basis_keys,X in blocks:
        dim=len(basis_keys); k=X.shape[1]
        ix=(cols>=p0)&(cols<p0+dim)
        rr=rows[ix];cc=cols[ix]-p0; y=(vals[ix]+h)%p-h
        ptr=np.r_[0,np.cumsum(np.bincount(rr,minlength=m))]
        max_per_row=int(np.diff(ptr).max(initial=0))
        bound=max_per_row*h*h
        fold=None
        if segmented and bound>=2**24:
            # Split only the floating-point dot, not the represented matrix.
            # Both reduction of each partial dot and folding its row are exact.
            ptr,ledger=split_csr(ptr,512)
            assert int(ptr[-1])==len(rr) and len(ledger)==len(ptr)-1
            assert np.array_equal(np.repeat(ledger,np.diff(ptr)),rr)
            fold=dev.data(ledger)
            bound=int(np.diff(ptr).max(initial=0))*h*h
        dtype=torch.float32 if bound<2**24 else torch.float64
        assert bound<(2**24 if dtype==torch.float32 else 2**53)
        mat=torch.sparse_csr_tensor(dev.data(ptr),dev.data(cc.astype(np.int64)),
            dev.data(y).to(dtype),size=(len(ptr)-1,dim),device='cuda')
        start=time.monotonic()
        for j in range(0,k,tile):
            T=X[:,j:j+tile]
            assert T.min(initial=0)>=0 and T.max(initial=0)<p
            T=dev.center(dev.data(T.astype(np.int16,order='C')).to(torch.int32)).to(dtype)
            v=torch.sparse.mm(mat,T).to(torch.int64)
            if fold is not None:
                full=torch.zeros((m,T.shape[1]),device='cuda',dtype=torch.int64)
                full.index_add_(0,fold,torch.remainder(v,p))
                v=full
            coef[k0+j:k0+j+T.shape[1]]=torch.remainder(v,p).cpu().numpy().T
        p0+=dim;k0+=k
        cstats.append(dict(basis_width=k,coordinate_count=dim,coefficient_nonzero=len(rr),
            exact_dot_bound=bound,precision=str(dtype),segments=len(ptr)-1 if fold is not None else None,
            apply_wall_seconds=time.monotonic()-start))
    coef.flush()
    with (dest/'augmented.u16c').open('wb') as out:
        for i in range(0,n,24):coef[i:i+24].tofile(out)
        rhs.astype('<u2').tofile(out)
    return cstats


def check_columns(prior,geometry,out,blocks,p,m,n,imag_sign):
    # Independent call to the regular route-by-route CUDA contraction, with
    # two columns from every source block, including the quartic scale.
    q=out/'direct-control'
    q.mkdir(exist_ok=True)
    offsets=np.cumsum([0,*[len(k) for k,_ in blocks]])
    k0=0; ids=[]
    for _,X in blocks:
        ids.extend(k0+j for j in sorted({0,X.shape[1]-1}))
        k0+=X.shape[1]
    x=np.zeros((offsets[-1],len(ids)),dtype=np.uint16)
    j=0
    for k,(_,X) in enumerate(blocks):
        for c in sorted({0,X.shape[1]-1}):
            x[offsets[k]:offsets[k+1],j]=X[:,c]
            j+=1
    d=load(geometry/'band-stage.json')
    for f in dict.fromkeys([*d['output_sha256'],'A3-routes.bin','A3-route-offsets.u64']):
        if f=='operands.npz':continue
        if not (q/f).exists():os.link(geometry/f,q/f)
        assert sh(geometry/f)==sh(q/f)
    z=q/'operands.npz'
    with np.load(geometry/z.name) as a:
        np.savez(z,X=x,**{k:a[k] for k in a.files if k!='X'})
    d['sources']=len(ids)
    d['source_sha256']=sh(z)
    d['output_sha256'][z.name]=d['source_sha256']
    put(q/'band-stage.json',d)
    gpu(prior,q,p,imag_sign=imag_sign,gpu_metric_rows=False,raw_field_output=True)
    with np.load(q/f'band-mod{p}.npz') as o:
        y=np.vstack((o['metric'],o['A3'])).T
    coef=np.memmap(out/'coeff.u16c',mode='r',dtype='<u2',shape=(n,m))
    assert np.array_equal(y,coef[ids])
    return dict(ordinals=ids,all_entries_match=True,device_replay_sha256=sh(q/'band-device.json'))


def run(fixtures,anchor,earlier,prior,compiler,rank,out,signed=None,root=None,limit=16000,
        segmented=False,prime=257,imag_sign=1,row_reference=None):
    assert prime in (257,269,277) and imag_sign in (-1,1)
    assert signed is not None or (prime==257 and imag_sign==1 and row_reference is None)
    row_reference=earlier if row_reference is None else row_reference
    out.mkdir(parents=True,exist_ok=True)
    with (out/'.sample.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        f=out/'sample-result.json'
        if f.is_file():
            x=load(f)
            assert x['source_momentum_degree']==(3 if signed is None else 4)
            assert x['prime']==prime
            assert x['imag']==imag_sign*next(j for j in range(1,prime) if j*j%prime==prime-1)%prime
            assert x['source_root_signed_layout_sha256']==(sh(signed/'layout.json') if signed else None)
            assert x['source_root_result_sha256']==(sh(root/'root-result.json') if root else None)
            assert x['earlier_root_source_sha256']==sh(earlier/'merged-source.npz')
            z=load(out/'planned-rows.json')
            assert z['exact_anchor_sha256']==sh(anchor/'layout.json')
            assert x['input_sha256']['plan']==sh(out/'planned-rows.json')
            return
        compute(fixtures,anchor,earlier,prior,compiler,rank,out,signed,root,limit,
                segmented,prime,imag_sign,row_reference)


def compute(fixtures,anchor,earlier,prior,compiler,rank,out,signed,root,limit,segmented,
            p,imag_sign,row_reference):
    assert (signed is None)==(root is None)
    out.mkdir(parents=True,exist_ok=True)
    grade=3 if signed is None else 4
    blocks,source=span(earlier,signed,root,p)
    keys=np.concatenate([k for k,_ in blocks])
    assert len(np.unique(keys,axis=0))==len(keys)
    plan,ids=sampling_plan(out,anchor,row_reference,24-2*(grade-1),26-2*(grade-1),limit)
    # This placeholder carries only the coordinate list. The actual coefficients
    # are provided from independently authenticated root blocks in apply_blocks.
    q=out/'geometry-source.npz'
    np.savez(q,source_keys=keys,X=np.zeros((len(keys),1),dtype=np.uint16))
    geometry=out/'geometry'
    stage(fixtures,anchor,prior/'stage.npz',geometry,24-2*(grade-1),26-2*(grade-1),
          test_source=q,field_source=p,literal_pivots=plan)
    subprocess.run([str(compiler.resolve()),str(geometry)],check=True)
    d,r,c,v,b,routes=make_operator(prior,geometry,p,imag_sign)
    details=apply_blocks(d,r,c,v,b,blocks,out,segmented=segmented)
    n=sum(x['width'] for x in source)
    m=len(b)
    control=None
    if grade==3:
        q0=load(earlier/'fit/dense-inputs.json')
        assert q0['columns']==n
        old=earlier/'fit/augmented.u16c'
        assert sh(old)==q0['files'][old.name]
        D=np.memmap(old,mode='r',dtype='<u2',shape=(n+1,q0['rows']))
        y=np.memmap(out/'augmented.u16c',mode='r',dtype='<u2',shape=(n+1,m))
        for i in range(0,n+1,24):assert np.array_equal(D[i:i+24,ids],y[i:i+24])
    else:
        control=check_columns(prior,geometry,out,blocks,p,m,n,imag_sign)
    ranks={}
    for tag,width in (('coeff',n),('augmented',n+1)):
        args=[str(rank.resolve()),str(m),str(width),str(out/(tag+'.u16c')),'1']
        ranks[tag]=json.loads(subprocess.check_output(args))
        assert ranks[tag]['prime']==p and ranks[tag]['rows']==m and ranks[tag]['columns']==width
    f=out/'sample-result.tmp.json'
    put(f,dict(source_momentum_degree=grade,prime=p,imag=d.i,
        columns=n,literal_sample_rows=m,ranks=ranks,source_blocks=source,exact_dot_blocks=details,
        route_records=routes,nonzero_operator_entries=len(v),
        independent_direct_cuda_control=control,
        source_root_basis_directory=str(root.resolve()) if root is not None else None,
        source_root_result_sha256=sh(root/'root-result.json') if root is not None else None,
        source_root_signed_layout_sha256=sh(signed/'layout.json') if signed is not None else None,
        earlier_root_source_sha256=sh(earlier/'merged-source.npz'),
        old_staged_byte_parity=(grade==3),full_literal_layout_claim=False,
        input_sha256=dict(plan=sh(plan),geometry=sh(geometry/'band-stage.json'),
            routes=sh(geometry/'A3-routes.bin'),coefficients=sh(out/'coeff.u16c'),
            augmented=sh(out/'augmented.u16c'))))
    f.replace(out/'sample-result.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixtures','anchor','earlier','prior','compiler','rank','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--signed',type=Path)
    p.add_argument('--root',type=Path)
    p.add_argument('--limit',type=int,default=16000)
    p.add_argument('--segmented',action='store_true')
    p.add_argument('--prime',type=int,choices=(257,269,277),default=257)
    p.add_argument('--imag-sign',type=int,choices=(-1,1),default=1)
    p.add_argument('--row-reference',type=Path)
    run(**vars(p.parse_args()))
