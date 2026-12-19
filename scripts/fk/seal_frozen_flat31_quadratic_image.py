#!/usr/bin/env python3
"""Bind the full quadratic PBW31 classification to the two exact lifts."""
import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def run(parent,out):
    a=parent/'frozen-flat31-quadratic-threeform-spinor-20261119'
    b=parent/'frozen-flat-spinor31-corrected-lift-20261119'
    K=a/'quadratic.json'; k=load(K)
    D={x['irrep_dimension']:x['strict_harmonic_residual_size'] for x in k['decomposition']}
    assert D=={32:0,320:350,1408:128,3520:0}
    assert k['strict_quadratic_dimension']==sum(j for j,w in D.items() if w==0)==3552
    info={}
    for p,dim,rowsA,rowsM,width in ((b,32,9544,10872,25),(a,3520,46044,47646,92)):
        d=p/'full'; names=('spinor-exact-witness.json','band-stage.json','operands.npz')
        w,s=map(load,(d/names[0],d/names[1]))
        anchor=p/'anchor'
        layout=anchor/('layout.json' if dim==32 else 'full-layout.json')
        basis=anchor/'exact-leading-sources.npz'
        assert s['anchor_sha256']==sh(layout) and s['source_sha256']==sh(basis)
        assert [load(layout)[x] for x in ('A3_rows','metric_rows')]==[rowsA,rowsM]
        assert w['all_residuals_zero'] and not w['failing_rows']
        assert [w['A3_rows'],w['metric_rows'],w['source_columns']]==[rowsA,rowsM,width]
        assert s.get('complete_literal_layout',dim==32) and s['maximum_target_grade']==31
        assert sum(s['A3'].values())==rowsA and sum(s['metric'].values())==rowsM
        assert w['rows']==rowsA+rowsM
        for name,expected in w['input_sha256'].items():
            assert sh(d/name)==expected
        O=np.load(d/names[2]); assert O['X'].shape[1]==width
        r=O['rhs']; nz=np.flatnonzero(np.any(r,axis=1))
        assert r.shape==(rowsA,2) and len(nz)==(14 if dim==32 else 1)
        assert np.all(nz<s['A3']['A31'])
        if dim==3520:
            assert O['rows'][nz[0],0]==0xfffffffe and r[nz[0]].tolist()==[2,0]
            assert len(load(d/'exact-bands-device.json')['fields'])==7
        info[str(dim)]=dict(three_form_rows=rowsA,metric_quotient_rows=rowsM,
            source_covariants=width,lift_coefficients=len(w['source_coefficients']),
            input_sha256={n:sh(d/n) for n in names})
    put(out,dict(schema='frozen-flat-pbw31-quadratic-image-complete-v1',
        target_classification_sha256=sh(K),
        PBW_degree=31,momentum_degrees_covered=[0,1,2],
        target_and_image_dimensions=[0,0,3552],exact_lifts=info,
        scope='Pure PBW31 only, on the full reduced shell. No assertion for other grades, mixed PBW outputs, or independent off-shell K.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('parent','out'):p.add_argument(x,type=Path)
    run(**vars(p.parse_args()))
