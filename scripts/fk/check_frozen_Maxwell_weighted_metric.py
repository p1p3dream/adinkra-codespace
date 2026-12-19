#!/usr/bin/env python3
"""Independently replay the integral metric chart numerators for every field."""

import argparse
import json
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import decode_signed
from transport_frozen_Maxwell_receivers import digest


def run(stage,fields,cap,out):
    P=json.loads(cap.read_text())
    m=np.load(stage/'metric-gauge.npz')
    A=decode_signed(np.load(stage/'weighted-packet.npz')).astype(object)
    off=m['offsets']; ix=m['indices']
    xr=m['real']; xi=m['imag']
    n=int(m['sector_ends'][0])
    B=np.zeros((len(off)-1,A.shape[1]),dtype=object)
    C=np.zeros(B.shape,dtype=object)
    for j,(a,b) in enumerate(zip(off,off[1:])):
        if a==b: continue
        X=A[ix[a:b]]
        B[j]=xr[a:b].astype(object)@X
        C[j]=xi[a:b].astype(object)@X
    checked=0
    for p in P['primes']:
        br,bi=(x%p for x in (B,C))
        for t in ('plus','minus'):
            f=fields/f'{p}-{t}'
            d=json.loads((f/'device.json').read_text())
            r=np.load(f/'rows.npz')
            assert d['residue_sha256']==digest(f/'rows.npz')
            v=(br+d['i_residue']*bi)%p
            assert np.array_equal(v[:n],r['Metric26']%p)
            assert np.array_equal(v[n:],r['Metric24']%p)
            checked+=v.size
    result=dict(schema='11d-frozen-Maxwell-weighted-integral-metric-independent-replay-v1',
        capacity_sha256=digest(cap),metric_bank_sha256=digest(stage/'metric-gauge.npz'),
        normalized_stage_sha256=digest(stage/'packet.json'),integer_chart_scale=int(m['denominator']),
        exact_original_row_products=B.size,exact_elementwise_field_controls=checked,
        exact_maximum_real_numerator=str(np.abs(B).max(initial=0)),
        exact_maximum_imaginary_numerator=str(np.abs(C).max(initial=0)),
        scope='Returns the physical metric numerator at the archived common scale; CUDA already uses this scale.')
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(checked,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('stage','fields','cap','out'):
        p.add_argument(a,type=Path)
    z=p.parse_args()
    run(z.stage,z.fields,z.cap,z.out)
