#!/usr/bin/env python3
"""Compare the CUDA sparse metric contraction with the sealed int64 result."""

import argparse
from pathlib import Path
from time import monotonic

import numpy as np

from run_frozen_flat_top_leading import load, put, sh


def run(template, out):
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_flat_top_bands import literal_metric_cuda

    S=load(template/'band-stage.json')
    D=load(template/'band-device.json')
    p,i=D['prime'],D['imag']
    assert D['input_sha256']==sh(template/'band-stage.json')
    for k in ('operands.npz','metric-gauge.npz'):
        assert S['output_sha256'][k]==sh(template/k)
    pack=template/f'band-mod{p}.npz'
    assert sh(pack)==D['output_sha256']
    ref=np.load(pack)['metric']
    x=np.load(template/'operands.npz')['X']
    bank=np.load(template/'metric-gauge.npz')
    dev=Device(p,i,wide=p>359)
    t=monotonic()
    T=dev.center(dev.data((x%p).astype(np.int32)))
    got=literal_metric_cuda(dev,T,bank,template)
    elapsed=monotonic()-t
    assert got.shape==ref.shape and np.array_equal(got,ref)
    # Independently perturb the coefficient on a populated metric source
    # coordinate and require a matching nonzero modular difference.
    off=bank['offsets']
    ids=bank['indices']
    co=(bank['real']%p+i*(bank['imag']%p))%p
    j=int(ids[np.flatnonzero(co)[0]])
    col=dev.center(T[:,0:1].clone())
    col[j,0]=dev.center(col[j,0]+1)
    test=literal_metric_cuda(dev,col,bank,template)
    rows=np.searchsorted(off,np.flatnonzero(ids==j),side='right')-1
    delta=np.zeros(len(ref),dtype=np.int64)
    np.add.at(delta,rows,co[ids==j]*pow(int(bank['denominator']),-1,p))
    assert np.any(delta%p)
    assert not np.any((test[:,0]-ref[:,0]-delta)%p)
    put(out,dict(prime=p,imag=i,rows=len(got),columns=got.shape[1],
        values_checked=got.size,all_equal_to_host_int64=True,mutated_coordinate=j,
        mutation_detected_rows=int(np.count_nonzero(delta%p)),gpu_path_wall_seconds=elapsed,
        exact_fp_integer_dot_bound=dev.max_dot_bound,input_sha256={
            k:sh(template/k) for k in ('band-stage.json','band-device.json','metric-gauge.npz')}))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('template',type=Path)
    a.add_argument('out',type=Path)
    run(**vars(a.parse_args()))
