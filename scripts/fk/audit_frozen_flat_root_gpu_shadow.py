#!/usr/bin/env python3
"""Compare exact CUDA-root replay digits with the original continuation."""

import argparse
from pathlib import Path

from run_frozen_flat_top_leading import load, put, sh


def run(baseline, shadow, out, start, stop):
    a,b=(load(p/'prime-power-status.json') for p in (baseline,shadow))
    keys=('prime','anchor_receipt_sha256','literal_stage_sha256','signed_layout_sha256',
          'earlier_sha256','factor_sha256','trace_sha256','verified_all_signed_root_rows',
          'verified_literal_pivot_rows')
    assert all(a[k]==b[k] for k in keys)
    assert start>1 and stop<=min(a['digits_verified'],b['digits_verified'])
    assert b['gpu_root_integer_residuals'] and b['centered_float32_root_basis']
    records=[]
    for k in range(start,stop+1):
        x,y=(r['digits'][k-1] for r in (a,b))
        assert x['digit']==y['digit']==k
        f=f'digit-{k:04d}.npy'
        assert sh(baseline/f)==x['digit_sha256']==y['digit_sha256']==sh(shadow/f)
        records.append(dict(digit=k,sha256=x['digit_sha256'],
            baseline_seconds=x['seconds'],shadow_seconds=y['seconds']))
    put(out,dict(all_digit_bytes_identical=True,from_digit=start,through_digit=stop,
        certified_root_rows=b['verified_all_signed_root_rows'],
        pivot_rows=b['verified_literal_pivot_rows'],
        centered_float32_root_basis=b['centered_float32_root_basis'],
        baseline_seconds=sum(t['baseline_seconds'] for t in records),
        shadow_seconds=sum(t['shadow_seconds'] for t in records),records=records,
        timings_are_shared_device_samples=True))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('baseline','shadow','out'):
        p.add_argument(k,type=Path)
    p.add_argument('start',type=int)
    p.add_argument('stop',type=int)
    run(**vars(p.parse_args()))
