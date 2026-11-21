#!/usr/bin/env python3
"""Pin exact input-product mutations for the proposed first closure slice."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LAYOUTS = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']


def verified_view(key, array_index, dtype, shape):
    info = LAYOUTS[key]
    path = ROOT / info['path']
    assert path.stat().st_size == info['expected_bytes']
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    assert digest.hexdigest() == info['sha256']
    return np.memmap(path, dtype=dtype, mode='r',
                     offset=info['arrays'][array_index]['offset'], shape=shape)


bf = verified_view('QGAUGEP1', 0, '<i4', (32, 231, 352))
six_fb = verified_view('QGAUGEP1', 1, '<i4', (11, 32, 352, 231))
lift = verified_view('BOSGAUH1', 0, '<i8', (528, 66, 231))
translation = verified_view('BOSGAUH1', 1, '<i4', (11, 528))

# First charge pair and p0. The output cell is metric row 0, column 1.
row, column, intermediate = 0, 1, 0
left = bf[0, row, :]
right = six_fb[0, 0, :, column]
contributors = [(int(f), int(left[f]), int(right[f]))
                for f in np.flatnonzero((left != 0) & (right != 0))]
assert contributors == [(intermediate, -2, 3)]
product = 2 * sum(a * b for _, a, b in contributors)
shift = 12 * int(translation[0, 0]) if row == column else 0
closure = product - shift
gauge = 2 * int(lift[0, 0, column])
assert (product, shift, closure, gauge) == (-12, 0, -12, -144)
assert 12 * closure - gauge == 0

# Algebraic isolated mutations. The pinned payloads are never modified.
bf_delta = 1
six_fb_delta = 1
bf_mutated_product = product + 2 * bf_delta * int(right[intermediate])
six_fb_mutated_product = product + 2 * int(left[intermediate]) * six_fb_delta
assert (bf_mutated_product, six_fb_mutated_product) == (-6, -16)
assert 12 * (bf_mutated_product - shift) - gauge == 72
assert 12 * (six_fb_mutated_product - shift) - gauge == -48

print(json.dumps({
    'schema': 'offshell11-product-mutation-witness-v1',
    'input_sha256': {key: LAYOUTS[key]['sha256'] for key in ('QGAUGEP1', 'BOSGAUH1')},
    'charge_pair': [0, 0], 'momentum_axis': 0,
    'output_cell': {'sector': 'metric', 'row': row, 'column': column},
    'unique_product_contributor': {'intermediate_fermion': intermediate,
                                   'BF': int(left[intermediate]),
                                   'six_FB': int(right[intermediate])},
    'baseline': {'product': product, 'translation': shift,
                 'closure': closure, 'gauge_lift': gauge, 'scaled_residual': 0},
    'mutations': [
        {'input': 'BF[0,0,0]', 'delta': bf_delta,
         'mutated_product': bf_mutated_product,
         'scaled_residual': 72},
        {'input': 'six_FB[0,0,0,1]', 'delta': six_fb_delta,
         'mutated_product': six_fb_mutated_product,
         'scaled_residual': -48},
    ],
    'scope': 'algebraic single-cell input-mutation controls for the proposed P02 slice; no GPU execution or full closure replay',
}, indent=2, sort_keys=True))
