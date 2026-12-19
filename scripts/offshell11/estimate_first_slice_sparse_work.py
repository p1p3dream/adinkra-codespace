#!/usr/bin/env python3
"""Count exact adjacency work for the proposed first closure slice."""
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

bf_nz = bf != 0
s_nz = six_fb != 0
kf_nz = kf != 0
j_nz = j9 != 0
bf_count = int(np.count_nonzero(bf_nz))
s_count = int(np.count_nonzero(s_nz))
boson_products = int(np.count_nonzero(bf_nz, axis=0).astype(np.int64)
                     @ np.count_nonzero(s_nz, axis=1).astype(np.int64))
fermion_products = int(np.count_nonzero(s_nz, axis=0).astype(np.int64)
                      @ np.count_nonzero(bf_nz, axis=1).astype(np.int64))
euler_products = int(np.count_nonzero(j_nz, axis=0).astype(np.int64)
                    @ np.count_nonzero(kf_nz, axis=1).astype(np.int64))

# At p0, K_B uses all 11 metric gauge parameters and only form-pair
# parameters with both indices in 1..10. The 55 other boson rows vanish.
def pair_index(a, b):
    return a * (21 - a) // 2 + b - a - 1


active_boson_parameters = list(range(11)) + [
    11 + pair_index(a, b) for a in range(1, 11) for b in range(a + 1, 11)
]
assert len(active_boson_parameters) == 56
active_boson_lift_nz = int(np.count_nonzero(boson_lift[active_boson_parameters]))
fermion_gauge_nz = int(np.count_nonzero(h9))
assert (bf_count, s_count, boson_products, fermion_products,
        euler_products, active_boson_lift_nz, fermion_gauge_nz) == (
            616, 1430, 2988, 4170, 9918, 130, 136)
degree_maxima = {
    'BF_row': int(np.count_nonzero(bf_nz, axis=1).max()),
    'BF_column': int(np.count_nonzero(bf_nz, axis=0).max()),
    'six_FB_row': int(np.count_nonzero(s_nz, axis=1).max()),
    'six_FB_column': int(np.count_nonzero(s_nz, axis=0).max()),
    'J9_row': int(np.count_nonzero(j_nz, axis=1).max()),
    'KF_column': int(np.count_nonzero(kf_nz, axis=0).max()),
}
amplitude_maxima = {
    'BF': int(np.abs(bf).max()), 'six_FB': int(np.abs(six_fb).max()),
    'J9': int(np.abs(j9).max()), 'KF': int(np.abs(kf).max()),
    'boson_lift': int(np.abs(boson_lift).max()), 'fermion_lift': int(np.abs(h9).max()),
}
assert degree_maxima == {'BF_row': 3, 'BF_column': 4, 'six_FB_row': 8,
                         'six_FB_column': 11, 'J9_row': 11, 'KF_column': 9}
assert amplitude_maxima == {'BF': 2, 'six_FB': 3, 'J9': 96, 'KF': 1,
                            'boson_lift': 108, 'fermion_lift': 108}
boson_one_path_bound = min(degree_maxima['BF_row'], degree_maxima['six_FB_column']) * 2 * 3
fermion_one_path_bound = min(degree_maxima['six_FB_row'], degree_maxima['BF_column']) * 3 * 2
euler_bound = min(degree_maxima['J9_row'], degree_maxima['KF_column']) * 96
assert (boson_one_path_bound, fermion_one_path_bound, euler_bound) == (18, 24, 864)

print(json.dumps({
    'schema': 'offshell11-first-slice-sparse-work-v1',
    'input_sha256': {key: LAYOUTS[key]['sha256'] for key in
                     ('QGAUGEP1', 'EQSUSYP1', 'FERMEUH1', 'BOSGAUH1')},
    'charge_pair': [0, 0], 'momentum_axis': 0,
    'output_cells': {'boson': 231 * 231, 'fermion': 352 * 352,
                     'total': 231 * 231 + 352 * 352},
    'selected_nonzeros': {'BF': bf_count, 'six_FB': s_count,
                          'J9': int(np.count_nonzero(j_nz)),
                          'KF': int(np.count_nonzero(kf_nz)),
                          'boson_active_gauge_lift': active_boson_lift_nz,
                          'fermion_gauge_lift': fermion_gauge_nz},
    'degree_maxima': degree_maxima,
    'amplitude_maxima': amplitude_maxima,
    'conservative_first_slice_residual_bounds': {
        'boson_metric_scaled': 12 * (2 * boson_one_path_bound + 12) + 2 * 108,
        'boson_form_scaled': 9 * (2 * boson_one_path_bound + 12) + 108,
        'fermion_scaled': 9 * (2 * fermion_one_path_bound + 12) + euler_bound + 108,
        'scope': 'absolute per-cell bounds at charge pair (0,0), p0 only; not bounds for later slices or arbitrary compositions',
    },
    'product_contributions': {
        'boson_one_path': boson_products, 'fermion_one_path': fermion_products,
        'boson_two_paths': 2 * boson_products,
        'fermion_two_paths': 2 * fermion_products,
        'J9_KF': euler_products,
    },
    'full_grid_adjacency_lookups': {
        'BF_row_into_six_FB_dense': bf_count * 231,
        'BF_column_into_six_FB_dense': bf_count * 352,
        'J9_row_into_KF_dense': int(np.count_nonzero(j_nz)) * 352,
        'combined': bf_count * (231 + 352) + int(np.count_nonzero(j_nz)) * 352,
        'charge_pair_symmetry': 'alpha=beta=0, so evaluate one path and double the exact integer product',
    },
    'gauge_support': {'active_boson_rows': 56, 'inactive_boson_rows': 175,
                      'boson_lift_nonzeros_on_active_rows': active_boson_lift_nz,
                      'active_fermion_rows': 32, 'inactive_fermion_rows': 320,
                      'fermion_lift_nonzeros': fermion_gauge_nz},
    'translation_diagonal_cells': 231 + 352,
    'scope': 'selected-slice adjacency and support census only; not runtime, GPU benchmark, complete residual support or closure replay',
}, indent=2, sort_keys=True))
