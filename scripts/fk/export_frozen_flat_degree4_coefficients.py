#!/usr/bin/env python3
"""Snapshot a checked quartic lift prefix into compact Gaussian coefficient residues."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load, put, sh


def projection(anchor,d3,d4,status,N):
    early=anchor/'exact-leading-sources.npz'
    assert sh(early)==status['earlier_basis_sha256']
    with np.load(early) as e:
        start=e['X'].shape[1]
    chosen=list(range(start))
    for q,n in zip((d3,d3,d4,d4),status['deterministic_basis_order'],strict=True):
        f=q/(n+'.basis.json')
        r=load(f)
        assert r['prime']==status['prime'] and r['nonzero_original_residuals']==0
        ids=r['independent_identity_rows']
        assert len(ids)==r['basis_columns'] and len(ids)==len(set(ids)) and all(0<=i<r['columns'] for i in ids)
        chosen.extend(start+i for i in ids)
        start+=r['columns']
    assert len(chosen)==N['sample_shape'][1]
    return np.asarray(chosen,dtype=np.int64),start


def run(anchor,d3,d4,normalization,digits,out,last):
    path=digits/'prime-power-status.json'
    data=path.read_bytes()
    status=json.loads(data)
    if last is None:
        last=status['digits_verified']
    assert 1<=last<=status['digits_verified']
    assert status['prime']==257 and sh(normalization)==status['common_pivots_sha256']
    N=load(normalization)
    ids,n=projection(anchor,d3,d4,status,N)
    records=status['digits'][:last]
    assert [q['digit'] for q in records]==list(range(1,last+1))
    x=np.zeros((len(ids),2),dtype=object)
    p=status['prime']; modulus=p**last
    keep=np.ones(len(ids),dtype=bool)
    keep[np.asarray(N['pivot_columns'])]=False
    for r in reversed(records):
        f=digits/f"digit-{r['digit']:04d}.npy"
        assert sh(f)==r['sha256']
        U=np.load(f,mmap_mode='r')
        assert U.shape==(n,2) and U.dtype==np.dtype('<u2')
        v=U[ids]
        assert v.max()<p and not np.any(v[keep])
        x*=p
        x+=v.astype(object)
    out.parent.mkdir(parents=True,exist_ok=True)
    frozen=dict(**status)
    frozen.update(digits=records,digits_verified=last,modulus_bits=modulus.bit_length())
    snapshot=out.with_name(out.stem+'-status.json')
    put(snapshot,frozen)
    put(out,dict(schema='11d-PBW28-normalized-coefficient-prime-power-v1',
        prime=p,exponent=last,modulus=str(modulus),digit_status_sha256=sh(snapshot),
        observed_production_status_sha256=hashlib.sha256(data).hexdigest(),
        digit_sha256=[r['sha256'] for r in records],
        common_pivots_sha256=status['common_pivots_sha256'],
        source_coordinates_sha256=status['source_coordinates_sha256'],
        coefficient_shape=list(x.shape),coefficients=[str(v) for v in x.ravel()]))
    print('authenticated Gaussian coefficient prefix',last,'digits',modulus.bit_length(),'bits',flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('anchor','d3','d4','normalization','digits','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--last',type=int)
    run(**vars(a.parse_args()))
