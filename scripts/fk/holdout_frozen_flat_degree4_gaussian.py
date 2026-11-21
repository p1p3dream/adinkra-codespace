#!/usr/bin/env python3
"""Re-solve the fixed PBW28 Gaussian normalization at an independent prime."""

import argparse
import json
from pathlib import Path
import struct
import subprocess

import numpy as np

from frozen_Maxwell_signed_limbs import reduce_signed
from run_frozen_flat_degree4_sample import apply_blocks, span, split_csr
from run_frozen_flat_top_leading import load, put, sh


class Columns:
    def __init__(self, raw, ids):
        self.raw, self.ids=raw,ids
        self.shape=(raw.shape[0],len(ids))

    def __getitem__(self,t):
        r,c=t
        return self.raw[r,self.ids[c]]


def solve(A,b,p,kernel,work):
    work.mkdir(exist_ok=True)
    n=len(b)
    assert A.shape==(n,n) and (p-1)**2*n<2**63
    path=work/'augmented.u16c'
    np.vstack((A.T,b)).astype('<u2').tofile(path)
    v=work/'kernel.bin'
    r=json.loads(subprocess.check_output([str(kernel.resolve()),str(n),str(n+1),str(n),str(path),str(v)]))
    assert r['rank']==n and r['prime']==p and r['basis_columns']==1
    with v.open('rb') as f:
        assert struct.unpack('<8sIII',f.read(20))==(b'FKBAS001',p,n+1,1)
        x=np.fromfile(f,dtype='<u2').astype(np.int64)
    assert x.shape==(n+1,) and x[-1]==1
    x=(-x[:-1])%p
    assert np.array_equal(A@x%p,b)
    return x


def project_cpu(blocks, rows, ind, values, r, p):
    from scipy.sparse import csr_matrix
    result=[]
    offset=0
    half=p//2
    for k,X in blocks:
        q=len(k); width=X.shape[1]
        sel=(ind>=offset)&(ind<offset+q)
        rr=rows[sel]; ix=ind[sel]-offset
        ptr=np.r_[0,np.cumsum(np.bincount(rr,minlength=r))]
        ptr,fold=split_csr(ptr,512)
        assert np.array_equal(np.repeat(fold,np.diff(ptr)),rr)
        assert int(np.diff(ptr).max(initial=0))*half**2<2**24
        op=csr_matrix((((values[sel]+half)%p-half).astype(np.float32),ix,ptr),shape=(len(fold),q))
        v=np.empty((width,r),dtype=np.int64)
        for j in range(0,width,48):
            T=(X[:,j:j+48].astype(np.int16)+half)%p-half
            dot=op@np.ascontiguousarray(T,dtype=np.float32)
            a=np.zeros((r,T.shape[1]),dtype=np.int64)
            np.add.at(a,fold,dot.astype(np.int64)%p)
            v[j:j+T.shape[1]]=a.T%p
        result.append(v)
        offset+=q
    return np.vstack(result)


def run(sample,earlier_field,d3_257,d4_signed,d4_257,d4_field,normalization,cache,out,cpu=False):
    if not cpu:
        import torch
        from run_frozen_Maxwell_degree31_gpu import Device
    else:
        from fixed_frozen_flat30_gaussian_lift import solve as solve_cpu
    out.mkdir(parents=True,exist_ok=True)
    s=load(sample/'sample-result.json')
    p=s['prime'];assert p in (269,277) and s['independent_direct_cuda_control']['all_entries_match']
    N=load(normalization);r=N['rank'];m,n=N['sample_shape']
    assert s['ranks']['coeff']['rank']==s['ranks']['augmented']['rank']==r
    assert s['input_sha256']['plan']==N['sampled_rows_sha256']
    assert [m,n]==[s['literal_sample_rows'],s['columns']]
    cols=np.asarray(N['pivot_columns']);rows=np.asarray(N['sample_row_indices'])
    f=cache/'checked-exact-pivots.json';C=load(f)
    o=cache/'operator/literal-square-operator.npz'
    h=load(cache/'operator/literal-square-operator.json')
    assert h['operator_sha256']==C['operator_sha256']==sh(o)
    assert C['normalization_sha256']==sh(normalization) and C['characteristic_zero_operator']
    layout=sample/'geometry/band-stage.json'
    assert sh(layout)==s['input_sha256']['geometry']
    key=sample/'geometry/source-keys.u32'
    assert sh(key)==load(layout)['output_sha256'][key.name]==h['source_coordinates_sha256']
    blocks,evidence=span(earlier_field,d4_signed,d4_field,p)
    assert evidence==s['source_blocks']
    choices=[];matching={}
    d3=load(earlier_field/'merged-source.json')
    first_coords=first_width=0
    for old,new,names in ((d3_257,earlier_field,('H23','scale24')), (d4_257,d4_field,('H21','scale22'))):
        for name in names:
            aa=load(old/(name+'.basis.json'));bb=load(new/(name+'.basis.json'))
            assert aa['prime']==257 and bb['prime']==p
            assert aa['independent_identity_rows']==bb['independent_identity_rows']
            assert aa['columns']==bb['columns'] and aa['basis_columns']==bb['basis_columns']
            matching[name]=dict(identity_rows=aa['basis_columns'],
                training_basis_sha256=aa['basis_sha256'],holdout_basis_sha256=bb['basis_sha256'],
                training_basis_report_sha256=sh(old/(name+'.basis.json')),
                holdout_basis_report_sha256=sh(new/(name+'.basis.json')))
            if name in ('H23','scale24'):
                assert bb['basis_sha256']==next(a['basis_sha256'] for a in d3['sources'] if a['case']==name)
                first_coords+=bb['columns'];first_width+=bb['basis_columns']
    assert first_coords<blocks[0][1].shape[0] and first_width<blocks[0][1].shape[1]
    keys=np.fromfile(key,dtype='<u4').reshape(-1,3)
    assert np.array_equal(keys,np.concatenate([k for k,_ in blocks]))
    offset=0
    for k,X in blocks:
        j=np.flatnonzero((cols>=offset)&(cols<offset+X.shape[1]))
        choices.append((j,cols[j]-offset))
        offset+=X.shape[1]
    assert offset==n
    with np.load(o) as a:
        ptr=a['offsets'];ind=a['indices'].astype(np.int64);den=a['denominators'];rhs=a['rhs']
        re,im=(reduce_signed({k:a[f'{tag}_{k}'] for k in ('values','signed_limbs')
                             if f'{tag}_{k}' in a},p).astype(np.int64) for tag in ('real','imag'))
        assert tuple(a['shape'])==(r,len(keys))
    lens=np.diff(ptr);rows64=np.repeat(np.arange(r),lens)
    assert ptr[-1]==len(rows64)==len(ind)==len(re)==len(im)
    inv=np.array([pow(int(d),-1,p) for d in den],dtype=np.int64)
    S=sample/'augmented.u16c'
    assert s['input_sha256']['augmented']==sh(S)
    sampled=np.memmap(S,mode='r',dtype='<u2',shape=(n+1,m))
    min_i=s['imag']; assert min_i**2%p==p-1 and 2*min_i<p
    coeff=[];weighted=[];fields=[]
    for tag,i in [('plus',min_i),('minus',p-min_i)]:
        work=out/tag
        work.mkdir(exist_ok=True)
        q=None if cpu else Device(p,i)
        reduced=(re+i*im)*inv[rows64]%p
        b=(rhs[:,0]+i*rhs[:,1])%p
        C=[(k,Columns(X,j)) for (k,X),(sel,j) in zip(blocks,choices,strict=True)]
        if cpu:
            a=np.vstack((project_cpu(C,rows64,ind,reduced,r,p),b))
            a.astype('<u2').tofile(work/'augmented.u16c')
        else:
            apply_blocks(q,rows64,ind,reduced,b,C,work,tile=48,segmented=True)
            a=np.memmap(work/'augmented.u16c',mode='r',dtype='<u2',shape=(r+1,r))
        assert np.array_equal(a[-1],b)
        if tag=='plus':
            assert np.array_equal(a[:-1],sampled[np.ix_(cols,rows)])
        A=a[:-1].T.astype(np.int64)
        x=solve_cpu(A,b,p) if cpu else solve(A,b,p,d4_field/'dense-kernel',work)
        assert np.array_equal(A@x%p,b)
        if tag=='plus':
            for k in range(0,m,1024):
                U=sampled[cols,k:k+1024].T.astype(np.int64)
                assert np.array_equal(U@x%p,sampled[-1,k:k+1024])
        co=np.zeros(n,dtype=np.uint16)
        co[cols]=x
        coeff.append(co)
        r0=0
        y=np.zeros(len(keys),dtype=np.uint16)
        for (_,X),(sel,j) in zip(blocks,choices,strict=True):
            half=p//2
            assert len(j)*half**2<2**24
            if len(j):
                v=(x[sel]+half)%p-half if cpu else q.center(q.data(x[sel]).to(torch.int32)).to(torch.float32)
                for a in range(0,X.shape[0],8192):
                    tile=X[a:a+8192,j].astype(np.int16,order='C')
                    if cpu:
                        Z=(tile+half)%p-half
                        Y=(Z.astype(np.float32)@v.astype(np.float32)).astype(np.int64)%p
                    else:
                        Z=q.center(q.data(tile).to(torch.int32)).to(torch.float32)
                        Y=torch.remainder((Z@v).to(torch.int64),p).cpu().numpy()
                    y[r0+a:r0+a+len(Y)]=Y
            r0+=X.shape[0]
        assert r0==len(y)
        weighted.append(y)
        fields.append(dict(imag=i,augmented_pivot_sha256=sh(work/'augmented.u16c'),
                           pivot_rows_verified=r))
        print('checked independent embedding',i,flush=True)

    def pair(src):
        u,v=(w.astype(np.int64) for w in src)
        re=(u+v)*pow(2,-1,p)%p
        im=(u-v)*pow(2*min_i,-1,p)%p
        assert np.array_equal((re+min_i*im)%p,u) and np.array_equal((re-min_i*im)%p,v)
        return np.column_stack((re,im)).astype('<u2')

    target=out/'gaussian-residue.npz'
    np.savez_compressed(target,coefficients=pair(coeff),weighted_source=pair(weighted))
    put(out/'gaussian-residue.json',dict(prime=p,imag=[min_i,p-min_i],common_pivots_sha256=sh(normalization),
        source_coordinates_sha256=sh(key),residue_sha256=sh(target),matching_root_basis_identity_rows=matching,
        row_count_checked=r,selected_literal_rows_only=True,independent_positive_sample_rows=m,
        positive_sample_minor_matches=True,device='cpu' if cpu else 'cuda',fields=fields,
        operator_sha256=sh(o),sample_sha256=sh(sample/'sample-result.json'),
        characteristic_zero_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('sample','earlier_field','d3_257','d4_signed','d4_257','d4_field','normalization','cache','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--cpu',action='store_true')
    run(**vars(a.parse_args()))
