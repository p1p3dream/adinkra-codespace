#!/usr/bin/env python3
"""Read-only two-cell controls for gauge and Euler closure terms."""
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
layouts = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
for key in ('QGAUGEP1', 'EQSUSYP1', 'BOSGAUH1', 'FERMEUH1'):
    info = layouts[key]
    path = ROOT / info['path']
    assert path.stat().st_size == info['expected_bytes']
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    assert digest.hexdigest() == info['sha256']


def view(key, index, dtype, shape):
    info = layouts[key]
    return np.memmap(ROOT / info['path'], dtype=dtype, mode='r',
                     offset=info['arrays'][index]['offset'], shape=shape)


bf = view('QGAUGEP1', 0, '<i4', (32, 231, 352))
six_fb = view('QGAUGEP1', 1, '<i4', (11, 32, 352, 231))
kf = view('EQSUSYP1', 1, '<i2', (11, 352, 352))
boson_lift = view('BOSGAUH1', 0, '<i8', (528, 66, 231))
translation = view('BOSGAUH1', 1, '<i4', (11, 528))
j9 = view('FERMEUH1', 1, '<i2', (528, 352, 352))
h9 = view('FERMEUH1', 2, '<i4', (528, 32, 352))

# Pair 0 is (alpha,beta)=(0,0); momentum coefficient 0 is p0.
assert int(translation[0, 0]) == 1
boson_row = boson_col = 0  # h_00 to h_00
assert np.count_nonzero(six_fb[0, 0, :, boson_col]) == 0
boson_product = 2 * int(bf[0, boson_row, :].astype(np.int64)
                        @ six_fb[0, 0, :, boson_col].astype(np.int64))
boson_translation = 12 * int(translation[0, 0])
boson_closure = boson_product - boson_translation
boson_gauge = 2 * int(boson_lift[0, 0, boson_col])  # K_h(xi)_00=2 p0 xi_0.
assert (boson_product, boson_translation, boson_closure, boson_gauge) == (0, 12, -12, -144)
assert 12 * boson_closure == boson_gauge

fermion_row = fermion_col = 33  # psi_(1,1) to itself
assert np.count_nonzero(bf[0, :, fermion_col]) == 0
fermion_product = 2 * int(six_fb[0, 0, fermion_row, :].astype(np.int64)
                          @ bf[0, :, fermion_col].astype(np.int64))
fermion_translation = 12 * int(translation[0, 0])
fermion_closure = fermion_product - fermion_translation
fermion_euler = int(j9[0, fermion_row, :].astype(np.int64)
                    @ kf[0, :, fermion_col].astype(np.int64))
fermion_gauge = 0  # The gauge image p_a epsilon vanishes at vector row a=1 for p0.
raw_fermion_lift = int(h9[0, fermion_row % 32, fermion_col])
assert raw_fermion_lift != 0  # The lift itself need not vanish.
assert (fermion_product, fermion_translation, fermion_closure,
        fermion_euler, fermion_gauge) == (0, 12, -12, -108, 0)
assert 9 * fermion_closure == fermion_euler + fermion_gauge

print(json.dumps({
    'schema': 'offshell11-minimal-closure-witnesses-v1',
    'input_sha256': {key: layouts[key]['sha256'] for key in
                     ('QGAUGEP1', 'EQSUSYP1', 'BOSGAUH1', 'FERMEUH1')},
    'charge_pair': [0, 0],
    'momentum_axis': 0,
    'boson': {'coordinate': 'h_00 -> h_00', 'product': boson_product,
              'translation': boson_translation, 'closure': boson_closure,
              'scaled_closure': 12 * boson_closure, 'gauge_lift': boson_gauge,
              'omit_gauge_residual': 12 * boson_closure},
    'fermion': {'coordinate': 'psi_(1,1) -> psi_(1,1)', 'product': fermion_product,
                'translation': fermion_translation, 'closure': fermion_closure,
                'scaled_closure': 9 * fermion_closure, 'euler_term': fermion_euler,
                'gauge_term': fermion_gauge, 'raw_H9_lift': raw_fermion_lift,
                'omit_euler_residual': 9 * fermion_closure - fermion_gauge},
    'scope': 'two exact cells of pinned historical component identities; not a full independent replay, new off-shell obstruction or candidate-family theorem',
}, indent=2, sort_keys=True))
