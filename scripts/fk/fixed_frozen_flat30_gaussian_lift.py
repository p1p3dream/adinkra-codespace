#!/usr/bin/env python3
"""Use fixed source and literal pivots to build comparable Gaussian residues."""
import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def pivots(path):
    import json
    j,k=path.read_text().splitlines()
    return json.loads(j),json.loads(k)


def plan(out):
    S=load(out/'dense-inputs.json'); d=load(out/'band-device.json')
    c=out/'fixed-column-pivots.jsonl'; r=out/'fixed-row-pivots.jsonl'
    C,cols=pivots(c); R,rows=pivots(r)
    assert C['rows']==R['columns']==S['rows'] and C['columns']==R['rows']==S['columns']
    rank=C['rank']
    assert rank==R['rank']==len(rows)==len(cols) and 0<rank<=min(S['rows'],S['columns'])
    assert C['prime']==R['prime']==S['prime']==257
    assert sorted(set(rows))==rows and sorted(set(cols))==cols
    assert 0<=rows[0] and rows[-1]<S['rows'] and cols[-1]<S['columns']
    put(out/'common-pivots.json',dict(pivot_columns=cols,pivot_rows=rows,rank=rank,
         original_shape=[S['rows'],S['columns']],A3_rows=d['A3_shape'][0],metric_rows=d['metric_shape'][0],
         origin_sha256={f.name:sh(f) for f in (c,r,out/'dense-inputs.json',out/'band-device.json')}))


def solve(a,b,p):
    u=np.column_stack((a,b)).astype(np.int64)%p
    n=len(u);assert u.shape==(n,n+1)
    for k in range(n):
        nz=np.flatnonzero(u[k:,k])
        if not len(nz):raise ValueError('fixed pivot square is singular in this embedding')
        j=k+int(nz[0]);u[[j,k]]=u[[k,j]]
        v=u[k]*pow(int(u[k,k]),-1,p)%p
        u[:,k:]=(u[:,k:]-u[:,k,None]*v[None,k:])%p
        u[k]=v
    assert np.array_equal(u[:,:-1],np.eye(n,dtype=np.int64))
    return u[:,-1]


def field(out,pivot,dest):
    D=load(out/'band-device.json'); p=D['prime']; i=D['imag']
    S=load(out/'band-stage.json'); assert S['source_field_prime']==p
    assert D['input_sha256']==sh(out/'band-stage.json')
    a=out/f'band-mod{p}.npz';assert sh(a)==D['output_sha256']
    o=out/'operands.npz';assert sh(o)==S['output_sha256'][o.name]
    U=np.load(a); A,M=U['A3'],U['metric']; V=np.load(o); R=V['rhs']
    P=load(pivot); cols=P['pivot_columns'];rows=np.asarray(P['pivot_rows'])
    b=(R[:,0]+i*R[:,1])%p
    selected=S.get('literal_pivots_sha256')
    if selected:
        assert selected==sh(pivot)
        assert len(M)==np.count_nonzero(rows<P['metric_rows']) and len(M)+len(A)==len(rows)
        K=np.vstack((M[:,cols],A[:,cols]))
        y=np.r_[np.zeros(len(M),dtype=np.int64),b]
    else:
        assert [len(M)+len(A),M.shape[1]]==P['original_shape']
        assert len(A)==P['A3_rows'] and len(M)==P['metric_rows']
        j=rows<len(M)
        K=np.empty((len(rows),len(cols)),dtype=np.int64)
        K[j]=M[np.ix_(rows[j],cols)];K[~j]=A[np.ix_(rows[~j]-len(M),cols)]
        y=np.zeros(len(rows),dtype=np.int64);y[~j]=b[rows[~j]-len(M)]
    x=solve(K,y,p)
    assert (p-1)**2*len(cols)<2**63
    types=[]
    for q,v in ((M,None),(A,b)):
        for j in range(0,len(q),8192):
            z=q[j:j+8192,cols].astype(np.int64)@x
            if v is not None:z-=v[j:j+8192]
            assert not np.any(z%p)
        types.append(len(q))
    X=V['X']; w=np.empty(len(X),dtype=np.uint16)
    for j in range(0,len(X),8192):w[j:j+8192]=X[j:j+8192,cols].astype(np.int64)@x%p
    dest.mkdir(parents=True,exist_ok=True)
    coef=np.zeros(P['original_shape'][1],dtype=np.uint16);coef[cols]=x
    np.savez_compressed(dest/'fixed-vector.npz',coefficients=coef,weighted_source=w)
    put(dest/'fixed-vector.json',dict(prime=p,imag=i,metric_rows=types[0],A3_rows=types[1],
        nonzero_residuals=0,characteristic_zero_claim=False,
        selected_literal_rows_only=bool(selected),
        common_pivots_sha256=sh(pivot),source_coordinates_sha256=S['output_sha256']['source-keys.u32'],
        basis_sha256=S['source_sha256'],matrix_sha256=sh(a),vector_sha256=sh(dest/'fixed-vector.npz')))


def pair(plus,minus,out):
    aa=plus/'fixed-vector.json';bb=minus/'fixed-vector.json'; a,b=map(load,(aa,bb))
    for k in ('prime','common_pivots_sha256','source_coordinates_sha256','basis_sha256',
              'selected_literal_rows_only','metric_rows','A3_rows'):
        assert a[k]==b[k]
    p,i=a['prime'],a['imag'];assert i*i%p==p-1 and (i+b['imag'])%p==0
    X=np.load(plus/'fixed-vector.npz'); Y=np.load(minus/'fixed-vector.npz')
    assert sh(plus/'fixed-vector.npz')==a['vector_sha256'] and sh(minus/'fixed-vector.npz')==b['vector_sha256']
    Q={}
    for s in ('weighted_source','coefficients'):
        u,v=X[s].astype(np.int64),Y[s].astype(np.int64)
        assert u.shape==v.shape
        re=(u+v)*pow(2,-1,p)%p; im=(u-v)*pow(2*i,-1,p)%p
        assert np.array_equal((re+i*im)%p,u) and np.array_equal((re-i*im)%p,v)
        Q[s]=np.column_stack((re,im)).astype(np.uint16)
    out.mkdir(parents=True,exist_ok=True)
    f=out/'gaussian-residue.npz';np.savez_compressed(f,**Q)
    put(out/'gaussian-residue.json',dict(prime=p,common_pivots_sha256=a['common_pivots_sha256'],
        source_coordinates_sha256=a['source_coordinates_sha256'],fields=[sh(aa),sh(bb)],
        residue_sha256=sh(f),row_count_checked=a['metric_rows']+a['A3_rows'],
        selected_literal_rows_only=a['selected_literal_rows_only']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);g=p.add_subparsers(dest='action',required=True)
    for k,ls in (('plan',('out',)),('field',('out','pivot','dest')),('pair',('plus','minus','out'))):
        o=g.add_parser(k)
        for v in ls:o.add_argument(v,type=Path)
    z=vars(p.parse_args());globals()[z.pop('action')](**z)
