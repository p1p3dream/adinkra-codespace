#!/usr/bin/env python3
"""Pair the full fixed-column PBW28 replays into a Gaussian starting digit."""

import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load, put, sh


KEY = np.dtype([('word','<u4'),('component','<u4'),('scale','<u4')])


def unpack(keys, order, path, p):
    with np.load(path) as source:
        x=source['X']
        y=np.ascontiguousarray(source['source_keys'],dtype='<u4').view(KEY).reshape(-1)
    assert x.shape==(len(y),1) and 0<x.min()<=x.max()<p
    z=np.searchsorted(keys,y,sorter=order)
    assert np.all(z<len(keys))
    pos=order[z]
    assert np.array_equal(keys[pos],y)
    assert np.all(pos[1:]>pos[:-1])
    w=np.zeros(len(keys),dtype=np.int64)
    w[pos]=x[:,0]
    return w


def run(pivots, samp_plus, samp_minus, plus, minus, out):
    P=load(pivots)
    assert P['independent_minor_replay']
    p=P['prime']; assert p==257
    cols=P['pivot_columns']; n=P['sample_shape'][1]
    basis=[]; checks=[]; geometry=[]; coefficients=[]; vec=[]; imag=[]
    for sample,path in ((samp_plus,plus),(samp_minus,minus)):
        r=path/'checked-field-lift.json'; d=load(r)
        assert d['complete_finite_field_lift'] and d['literal_rows']==621944
        assert d['nonzero_threeform_residuals']==d['nonzero_metric_residuals']==0
        assert d['fixed_pivots_sha256']==sh(pivots) and d['prime']==p
        s=sample/'sample-result.json'
        assert d['sample_sha256']==sh(s)
        S=load(s)
        assert S['source_blocks']==P['source_blocks'] and S['input_sha256']['plan']==P['sampled_rows_sha256']
        j=sample/'geometry/band-stage.json'
        assert sh(j)==S['input_sha256']['geometry']
        k=sample/'geometry/source-keys.u32'
        assert sh(k)==load(j)['output_sha256']['source-keys.u32']
        geometry.append(k)
        v=path/'weighted-source.npz'
        assert sh(v)==d['weighted_source_sha256']
        vec.append(v)
        W=load(path/'dense-witness.json')
        assert W['verified_zero_residual'] and W['prime']==p and len(W['coefficients'])==len(cols)
        assert all(sh(path/f)==h for f,h in W['input_sha256'].items())
        c=np.zeros(n,dtype=np.int64)
        c[cols]=W['coefficients']
        assert c.min()>=0 and c.max()<p
        coefficients.append(c)
        checks.append(sh(r))
        basis.append(sh(s))
        imag.append(d['imag'])
    assert sum(imag)==p and imag[0]*imag[0]%p==p-1
    assert sh(geometry[0])==sh(geometry[1])
    keys=np.fromfile(geometry[0],dtype=KEY)
    order=np.argsort(keys)
    ordered=keys[order]
    assert np.all(ordered[1:]!=ordered[:-1])
    left,right=[unpack(keys,order,v,p) for v in vec]
    i=imag[0]

    def reconstruct(a,b):
        re=(a+b)*pow(2,-1,p)%p
        im=(a-b)*pow(2*i,-1,p)%p
        assert np.array_equal((re+i*im)%p,a) and np.array_equal((re-i*im)%p,b)
        return np.column_stack((re,im)).astype('<u2')

    out.mkdir(parents=True,exist_ok=True)
    f=out/'gaussian-residue.npz'
    np.savez_compressed(f,coefficients=reconstruct(*coefficients),
        weighted_source=reconstruct(left,right))
    put(out/'gaussian-residue.json',dict(prime=p,imag=imag,
        common_pivots_sha256=sh(pivots),source_coordinates_sha256=sh(geometry[0]),
        residue_sha256=sh(f),fields=checks,samples=basis,full_lift_checked_in_both_embeddings=True,
        row_count_checked=621944,source_coordinates=len(keys),selected_literal_rows_only=False,
        characteristic_zero_claim=False))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('pivots','samp_plus','samp_minus','plus','minus','out'):
        parser.add_argument(key,type=Path)
    run(**vars(parser.parse_args()))
