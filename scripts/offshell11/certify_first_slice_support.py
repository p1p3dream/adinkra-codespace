#!/usr/bin/env python3
"""Complete potential-support census for the proposed imported first slice."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LAYOUTS = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']


def view(key, array_index, dtype, shape):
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


bf = view('QGAUGEP1', 0, '<i4', (32, 231, 352))[0]
six_fb = view('QGAUGEP1', 1, '<i4', (11, 32, 352, 231))[0, 0]
kf = view('EQSUSYP1', 1, '<i2', (11, 352, 352))[0]
j9 = view('FERMEUH1', 1, '<i2', (528, 352, 352))[0]
h9 = view('FERMEUH1', 2, '<i4', (528, 32, 352))[0]
boson_lift = view('BOSGAUH1', 0, '<i8', (528, 66, 231))[0]
translation = view('BOSGAUH1', 1, '<i4', (11, 528))
assert int(translation[0, 0]) == 1

boson_product = np.zeros((231, 231), dtype=bool)
for intermediate in range(352):
    boson_product[np.ix_(np.flatnonzero(bf[:, intermediate]),
                         np.flatnonzero(six_fb[intermediate, :]))] = True

fermion_product = np.zeros((352, 352), dtype=bool)
for intermediate in range(231):
    fermion_product[np.ix_(np.flatnonzero(six_fb[:, intermediate]),
                          np.flatnonzero(bf[intermediate, :]))] = True

fermion_euler = np.zeros((352, 352), dtype=bool)
for intermediate in range(352):
    fermion_euler[np.ix_(np.flatnonzero(j9[:, intermediate]),
                        np.flatnonzero(kf[intermediate, :]))] = True

boson_gauge = np.zeros((231, 231), dtype=bool)
# h_(0,a) is row a for a=0..10; the a=0 factor of two changes value,
# not support. A_(0,a,b), 1<=a<b<=10, occupies rows 66..110.
for parameter in range(11):
    boson_gauge[parameter, :] = boson_lift[parameter, :] != 0
row = 66
for a in range(1, 11):
    for b in range(a + 1, 11):
        parameter = 11 + a * (21 - a) // 2 + b - a - 1
        boson_gauge[row, :] = boson_lift[parameter, :] != 0
        row += 1
assert row == 111

fermion_gauge = np.zeros((352, 352), dtype=bool)
fermion_gauge[:32, :] = h9 != 0
boson_translation = np.eye(231, dtype=bool)
fermion_translation = np.eye(352, dtype=bool)
boson_union = boson_product | boson_gauge | boson_translation
fermion_union = fermion_product | fermion_euler | fermion_gauge | fermion_translation

# Rebuild all three product supports by output row rather than by shared
# intermediate index. This catches a wrong orientation or axis reduction.
alternate_boson = np.zeros_like(boson_product)
for output_row in range(231):
    for intermediate in np.flatnonzero(bf[output_row, :]):
        alternate_boson[output_row, np.flatnonzero(six_fb[intermediate, :])] = True
alternate_fermion = np.zeros_like(fermion_product)
alternate_euler = np.zeros_like(fermion_euler)
for output_row in range(352):
    for intermediate in np.flatnonzero(six_fb[output_row, :]):
        alternate_fermion[output_row, np.flatnonzero(bf[intermediate, :])] = True
    for intermediate in np.flatnonzero(j9[output_row, :]):
        alternate_euler[output_row, np.flatnonzero(kf[intermediate, :])] = True
assert np.array_equal(alternate_boson, boson_product)
assert np.array_equal(alternate_fermion, fermion_product)
assert np.array_equal(alternate_euler, fermion_euler)
# The pinned (0,1) product cell has one contributor. Removing that BF
# incidence in an isolated control must remove its product support.
mutated_boson_row = np.zeros(231, dtype=bool)
for intermediate in np.flatnonzero(bf[0, :]):
    if intermediate != 0:
        mutated_boson_row[np.flatnonzero(six_fb[intermediate, :])] = True
assert boson_product[0, 1] and not mutated_boson_row[1]


def record(mask):
    assert mask.dtype == bool and mask.flags.c_contiguous
    return {'potential_cells': int(mask.sum()),
            'row_major_u8_sha256': hashlib.sha256(mask.astype(np.uint8).tobytes()).hexdigest()}


sectors = {
    'boson': {'product': record(boson_product), 'gauge': record(boson_gauge),
              'translation': record(boson_translation), 'union': record(boson_union),
              'provably_unsupported': int(boson_union.size - boson_union.sum())},
    'fermion': {'product': record(fermion_product), 'euler': record(fermion_euler),
                'gauge': record(fermion_gauge), 'translation': record(fermion_translation),
                'union': record(fermion_union),
                'provably_unsupported': int(fermion_union.size - fermion_union.sum())},
}
assert (sectors['boson']['product']['potential_cells'],
        sectors['boson']['gauge']['potential_cells'],
        sectors['boson']['union']['potential_cells'],
        sectors['fermion']['product']['potential_cells'],
        sectors['fermion']['euler']['potential_cells'],
        sectors['fermion']['gauge']['potential_cells'],
        sectors['fermion']['union']['potential_cells']) == (
            1123, 130, 1169, 2324, 2757, 136, 3192)
assert boson_union[0, 0] and boson_union[0, 1] and fermion_union[33, 33]

print(json.dumps({
    'schema': 'offshell11-first-slice-support-v1',
    'input_sha256': {key: LAYOUTS[key]['sha256'] for key in
                     ('QGAUGEP1', 'EQSUSYP1', 'FERMEUH1', 'BOSGAUH1')},
    'charge_pair': [0, 0], 'momentum_axis': 0,
    'sectors': sectors,
    'total_potential_cells': int(boson_union.sum() + fermion_union.sum()),
    'total_unsupported_cells': int(boson_union.size + fermion_union.size
                                   - boson_union.sum() - fermion_union.sum()),
    'row_driven_product_supports_match': True,
    'dropped_BF_0_0_removes_boson_product_cell_0_1': True,
    'mask_encoding': 'C-order row-major bytes, one unsigned byte per output cell, 1 for potential support and 0 otherwise',
    'scope': 'complete potential support of imported first-slice BF/six_FB, translation, bosonic gauge, J9*KF and fermionic gauge terms; no coefficient cancellation, GPU replay or closure proof',
}, indent=2, sort_keys=True))
