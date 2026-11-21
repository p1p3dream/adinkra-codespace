#!/usr/bin/env python3
"""Construct and cross-check the exact signed PBW28 pivot-row operator."""

import argparse
from pathlib import Path
import subprocess

import numpy as np

from cache_frozen_flat30_literal_square import build, control
from run_frozen_flat_top_bands import gpu, stage
from run_frozen_flat_top_leading import load, put, sh


def run(fixtures, anchor, prior, compiler, sample, pivots, out):
    S=load(sample/'sample-result.json')
    P=load(pivots)
    assert P['source_sample_sha256']==sh(sample/'sample-result.json')
    assert P['independent_minor_replay'] and S['source_momentum_degree']==4
    p=S['prime']
    assert p==257 and S['imag']==16
    plan=sample/'planned-rows.json'
    assert sh(plan)==P['sampled_rows_sha256']==S['input_sha256']['plan']
    R=load(plan)
    cols=S['independent_direct_cuda_control']['ordinals']
    assert len(cols)==6 and S['independent_direct_cuda_control']['all_entries_match']
    D=sample/'direct-control'
    s=load(D/'band-stage.json')
    assert sh(D/'band-device.json')==S['independent_direct_cuda_control']['device_replay_sha256']
    assert sh(D/'operands.npz')==s['output_sha256']['operands.npz']
    assert sh(D/'source-keys.u32')==s['output_sha256']['source-keys.u32']
    keys=np.fromfile(D/'source-keys.u32',dtype='<u4').reshape(-1,3)
    with np.load(D/'operands.npz') as z:
        X=z['X']
    assert X.shape==(len(keys),len(cols))
    out.mkdir(parents=True,exist_ok=True)
    q=out/'six-source-control.npz'
    np.savez_compressed(q,source_keys=keys,X=X)
    b=out/'pivot-row-plan.json'
    put(b,dict(original_shape=[R['original_shape'][0],len(cols)],pivot_rows=P['pivot_rows'],
        metric_rows=R['metric_rows'],A3_rows=R['A3_rows'],normalization_sha256=sh(pivots)))
    t=out/'template'
    stage(fixtures,anchor,prior/'stage.npz',t,18,20,test_source=q,field_source=p,literal_pivots=b)
    subprocess.run([str(compiler.resolve()),str(t)],check=True)
    gpu(prior,t,p,gpu_metric_rows=False,raw_field_output=True)
    B=np.memmap(sample/'coeff.u16c',mode='r',dtype='<u2',
        shape=(S['columns'],S['literal_sample_rows']))
    assert sh(sample/'coeff.u16c')==S['input_sha256']['coefficients']
    with np.load(t/f'band-mod{p}.npz') as f:
        assert np.array_equal(np.vstack((f['metric'],f['A3'])).T,B[np.ix_(cols,P['sample_row_indices'])])
    cache=out/'operator'
    build(prior,t,cache)
    control(cache,t)
    E=load(cache/'literal-square-control.json')
    assert E['all_entries_match'] and E['rows']==P['rank'] and E['columns']==len(cols)
    put(out/'checked-exact-pivots.json',dict(rows=E['rows'],root_coordinate_count=len(keys),
        control_columns=cols,characteristic_zero_operator=True,
        normalization_sha256=sh(pivots),operator_control_sha256=sh(cache/'literal-square-control.json'),
        geometry_sha256=sh(t/'band-stage.json'),operator_sha256=E['operator_sha256']))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('fixtures','anchor','prior','compiler','sample','pivots','out'):
        parser.add_argument(key,type=Path)
    run(**vars(parser.parse_args()))
