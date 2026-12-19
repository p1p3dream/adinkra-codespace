#!/usr/bin/env python3
"""Infer Gaussian phases from paired fields and guard one-embedding trials."""
import argparse
from pathlib import Path

import numpy as np

from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load,put,sh


def profile(out,train,test):
    out.mkdir(parents=True,exist_ok=True)
    expected=None;known={};evidence=[]
    for f in train:
        d,x,z=packet(f)
        a=(d['common_pivots_sha256'],d['source_coordinates_sha256'])
        assert expected is None or expected==a
        if expected is None:
            expected=a;known={k:np.zeros(v.shape,dtype=bool) for k,v in x.items()}
        for s,v in x.items():known[s]|=v!=0
        evidence.append(dict(prime=d['prime'],receipt_sha256=z))
    modes={}
    for k,z in known.items():
        assert not np.any(z[:,0]&z[:,1]),'some coordinates mix both phases'
        modes[k]=z[:,0].astype(np.int8)+2*z[:,1].astype(np.int8)
    tested=[]
    for f in test:
        d,x,z=packet(f)
        assert (d['common_pivots_sha256'],d['source_coordinates_sha256'])==expected
        for s,v in x.items():
            b=modes[s]
            assert not np.any(v[b==0]) and not np.any(v[b==1,1]) and not np.any(v[b==2,0])
        tested.append(dict(prime=d['prime'],receipt_sha256=z))
    f=out/'phase-mask.npz';np.savez_compressed(f,**modes)
    put(out/'phase-mask.json',dict(common_pivots_sha256=expected[0],
        source_coordinates_sha256=expected[1],training=evidence,independent_tests=tested,
        phases={k:[int(np.count_nonzero(v==j)) for j in (0,1,2)] for k,v in modes.items()},
        mask_sha256=sh(f),scope='Empirical and independently tested phase mask, not a characteristic-zero theorem.'))


def infer(plus,masks,out):
    a=plus/'fixed-vector.json';x=plus/'fixed-vector.npz'; Q=load(a)
    assert Q['vector_sha256']==sh(x)
    f=masks/'phase-mask.json';d=load(f); z=masks/'phase-mask.npz'
    assert d['mask_sha256']==sh(z)
    assert all(Q[k]==d[k] for k in ('common_pivots_sha256','source_coordinates_sha256'))
    M=np.load(z);U=np.load(x);p=Q['prime'];i=Q['imag'];res={}
    for k in ('weighted_source','coefficients'):
        q=M[k];v=U[k].astype(np.int64)
        assert v.shape==q.shape and not np.any(v[q==0]),'previously zero source coordinate became nonzero'
        r=np.where(q==1,v,0);s=np.where(q==2,v*pow(i,-1,p)%p,0)
        assert np.array_equal((r+i*s)%p,v)
        res[k]=np.column_stack((r,s)).astype(np.uint16)
    out.mkdir(parents=True,exist_ok=True)
    t=out/'gaussian-residue.npz';np.savez_compressed(t,**res)
    put(out/'gaussian-residue.json',dict(prime=p,common_pivots_sha256=Q['common_pivots_sha256'],
        source_coordinates_sha256=Q['source_coordinates_sha256'],fields=[sh(a)],phase_mask_sha256=sh(f),
        inferred_from_one_embedding=True,residue_sha256=sh(t),row_count_checked=Q['A3_rows']+Q['metric_rows'],
        selected_literal_rows_only=Q.get('selected_literal_rows_only',False)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='action',required=True)
    a=s.add_parser('profile');a.add_argument('out',type=Path)
    a.add_argument('--train',type=Path,nargs='+',required=True);a.add_argument('--test',type=Path,nargs='+',required=True)
    a=s.add_parser('infer')
    for k in ('plus','masks','out'):a.add_argument(k,type=Path)
    d=vars(p.parse_args());globals()[d.pop('action')](**d)
