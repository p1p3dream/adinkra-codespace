#!/usr/bin/env python3
"""Independently check the complete modular three-form and metric output archive."""
import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load, put, sh


def run(out):
    a=load(out/'anchor-layout.json')
    anchor=out/'flat-top-layout.npz'
    assert sh(anchor)==a['layout_sha256']
    s=load(out/'signed-layout.json')
    assert s['highest_weight']==a['highest_weight'] and s['donor_dimension']==a['donor_dimension']
    assert s['minimum_source_momentum_degree']==s['maximum_source_momentum_degree']==3
    ans=[]
    for p in (257,269):
        w=out/f'p{p}'; f=w/'field-result.json'; d=load(f)
        assert d['verified_full_layout'] and d['prime']==p and d['donor_dimension']==a['donor_dimension']
        assert d['anchor_sha256']==sh(out/'anchor-layout.json')
        assert d['signed_layout_sha256']==sh(out/'signed-layout.json')
        assert d['weighted_source_sha256']==sh(w/'weighted-source.npz')
        device=w/'full/band-device.json'; D=load(device)
        assert d['full_device_sha256']==sh(device)
        assert d['fitting_certificate_sha256']==sh(w/'fit/dense-witness.json')
        stage=w/'full/band-stage.json'; S=load(stage)
        r=w/'full'/f'band-mod{p}.npz'; u=w/'full/operands.npz'
        assert D['output_sha256']==sh(r) and D['input_sha256']==sh(stage) and D['prime']==p
        assert S['output_sha256']['operands.npz']==sh(u) and S['complete_literal_layout']
        assert S['source_sha256']==d['weighted_source_sha256'] and S['source_field_prime']==p
        for z in s['leading_source_anchor_cases']:
            c=load(w/(z['name']+'.basis.json'))
            assert c['stage257_sha256']==z['sha256'] and c['rows']==z['rows'] and c['columns']==z['columns']
            assert c['basis_columns']==z['independent_Hom_dimension']
            assert c['nonzero_original_residuals']==0 and c['basis_sha256']==d['root_bases'][z['name']]['basis_sha256']
        with np.load(r) as R,np.load(u) as U,np.load(anchor) as V:
            order=list(S['A3'])
            assert order==sorted(order,key=lambda x:int(x[1:]))
            order=order[::-1]
            keys=np.concatenate([V[k] for k in order])
            exact=np.concatenate([V['rhs_'+k] if 'rhs_'+k in V else np.zeros((len(V[k]),2),dtype=np.int64)
                                  for k in order])
            assert np.array_equal(U['rows'],keys) and np.array_equal(U['rhs'],exact)
            i=D['imag'];assert i==d['imag'] and i*i%p==p-1
            val=(exact[:,0]+i*exact[:,1])%p
            assert np.any(val)
            assert R['A3'].shape==(a['A3_rows'],1) and R['metric'].shape==(a['metric_rows'],1)
            assert np.array_equal(R['A3'][:,0]%p,val) and not np.any(R['metric']%p)
        ans.append(dict(prime=p,imag=i,full_A3_rows=a['A3_rows'],full_metric_rows=a['metric_rows'],
                        independent_normalization_rows=int(np.count_nonzero(val)),field_receipt_sha256=sh(f)))
    put(out/'independent-full-field-archive.json',dict(fields=ans,
        donor_dimension=a['donor_dimension'],scope='Complete literal row residuals in the two recorded embeddings only.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    run(p.parse_args().out)
