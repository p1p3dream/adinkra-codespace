#!/usr/bin/env python3
"""Solve both embeddings at an unused prime and test every reachable row."""

import argparse
import os
from pathlib import Path

import numpy as np

from cache_frozen_flat30_literal_square import fixed_source
from fixed_frozen_flat30_gaussian_lift import pair
from run_frozen_flat_top_bands import gpu
from run_frozen_flat_top_leading import load, put, sh


def run(prior,signed,ref,holdout,template,out):
    out.mkdir(parents=True,exist_ok=True)
    s=load(signed/'layout.json')
    k=holdout/'merged-source.npz'; m=load(k.with_suffix('.json')); p=m['prime']
    assert p==269 and m['source_sha256']==sh(k)
    assert load(holdout/'root-result.json')['signed_layout_sha256']==sh(signed/'layout.json')
    for z in s['leading_source_anchor_cases']:
        f=z['name']+'.basis.json'
        a,b=(load(d/f) for d in (ref/'p257',holdout))
        assert b['prime']==p and b['basis_columns']==z['independent_Hom_dimension']
        assert a['independent_identity_rows']==b['independent_identity_rows']
        assert a['stage257_sha256']==b['stage257_sha256']==z['sha256']
        assert a['nonzero_original_residuals']==b['nonzero_original_residuals']==0
    piv=ref/'common-pivots.json'; cache=ref/'fixed-square-cache'
    assert load(cache/'literal-square-control.json')['all_entries_match']
    s0=load(template/'band-stage.json'); d0=load(template/'band-device.json')
    assert d0['input_sha256']==sh(template/'band-stage.json') and not s0['literal_pivots_sha256']
    assert s0['A3'].get('A21')==106433 and s0['metric'].get('Metric23')==58890
    assert {f:sh(template/f) for f in s0['output_sha256']}==s0['output_sha256']
    assert sh(template/'A3-routes.bin')==d0['routes_sha256']
    src=np.load(k); keys=src['source_keys']
    assert np.array_equal(keys,np.fromfile(template/'source-keys.u32',dtype='<u4').reshape(-1,3))
    Z=np.load(template/'operands.npz'); geometry={n:Z[n] for n in Z.files if n!='X'}
    fields=[]
    for sign,label in ((1,'plus'),(-1,'minus')):
        dest=out/label
        fixed_source(cache,piv,k,p,sign,dest)
        u=np.load(dest/'fixed-vector.npz')['weighted_source']
        w=dest/'full';w.mkdir(exist_ok=True)
        for f in dict.fromkeys([*s0['output_sha256'],'A3-routes.bin','A3-route-offsets.u64']):
            if f!='operands.npz':
                if not (w/f).is_file(): os.link(template/f,w/f)
                assert sh(w/f)==sh(template/f)
        q=w/'operands.npz'
        np.savez(q,X=u[:,None],**geometry)
        put(w/'band-stage.json',{**s0,'sources':1,'source_field_prime':p,
            'source_sha256':sh(dest/'fixed-vector.npz'),
            'output_sha256':{**s0['output_sha256'],q.name:sh(q)}})
        gpu(prior,w,p,sign,gpu_metric_rows=True,raw_field_output=True)
        d=load(w/'band-device.json')
        assert d['input_sha256']==sh(w/'band-stage.json')
        pr=w/f'band-mod{p}.npz';assert d['output_sha256']==sh(pr)
        with np.load(pr) as P:
            v=P['A3'][:,0]; met=P['metric'][:,0]
            rhs=geometry['rhs']; b=(rhs[:,0]+d['imag']*rhs[:,1])%p
            assert np.any(b) and np.array_equal(v,b) and not np.any(met)
            total=len(met)+len(v)
            assert total==279543
        fields.append(dict(imag=d['imag'],rows=total,device_sha256=sh(w/'band-device.json')))
    pair(out/'plus',out/'minus',out/'paired')
    put(out/'holdout-full-literal.json',dict(prime=p,both_embeddings_verified=True,
        all_reachable_literal_rows=279543,typed_full_literal_rows=509964,
        omitted_rows_forced_zero_by_operator_orders=True,
        field_checks=fields,residue_sha256=sh(out/'paired/gaussian-residue.npz'),
        characteristic_zero_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','signed','ref','holdout','template','out'):
        a.add_argument(k,type=Path)
    run(**vars(a.parse_args()))
