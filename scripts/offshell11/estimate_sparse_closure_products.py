#!/usr/bin/env python3
"""Exact adjacency-product census for a prospective GPU closure replay."""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['QGAUGEP1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
digest = hashlib.sha256()
with path.open('rb') as stream:
    for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
        digest.update(block)
assert digest.hexdigest() == layout['sha256']

bf = np.memmap(path, dtype='<i4', mode='r', offset=layout['arrays'][0]['offset'], shape=(32, 231, 352))
six_fb = np.memmap(path, dtype='<i4', mode='r', offset=layout['arrays'][1]['offset'], shape=(11, 32, 352, 231))
bf_col = np.count_nonzero(bf, axis=1).astype(np.int64)       # charge, intermediate fermion
bf_row = np.count_nonzero(bf, axis=2).astype(np.int64)       # charge, intermediate boson
fb_row = np.count_nonzero(six_fb, axis=3).astype(np.int64)   # momentum, charge, fermion
fb_col = np.count_nonzero(six_fb, axis=2).astype(np.int64)   # momentum, charge, boson
assert int(bf_col.sum()) == int(bf_row.sum()) == 19_712
assert int(fb_row.sum()) == int(fb_col.sum()) == 503_360
assert np.all(bf_row.sum(axis=1) == 616)
assert np.all(fb_row.sum(axis=2) == 1430)

boson_products = []
fermion_products = []
for momentum in range(11):
    for alpha in range(32):
        for beta in range(alpha, 32):
            boson_products.append(int(bf_col[alpha] @ fb_row[momentum, beta]
                                      + bf_col[beta] @ fb_row[momentum, alpha]))
            fermion_products.append(int(fb_col[momentum, alpha] @ bf_row[beta]
                                        + fb_col[momentum, beta] @ bf_row[alpha]))
assert len(boson_products) == len(fermion_products) == 11 * 528
boson_grid = 11 * 528 * 231 * 231
fermion_grid = 11 * 528 * 352 * 352
assert boson_grid == 309_920_688 and fermion_grid == 719_634_432
dense_boson_multiplies = 2 * boson_grid * 352
dense_fermion_multiplies = 2 * fermion_grid * 231
print(json.dumps({
    'schema': 'offshell11-sparse-closure-product-census-v1',
    'QGAUGEP1_sha256': layout['sha256'],
    'BF_nonzero': int(bf_col.sum()),
    'six_FB_nonzero': int(fb_row.sum()),
    'BF_nonzero_per_charge': 616,
    'six_FB_nonzero_per_momentum_charge': 1430,
    'BF_max_nonzero_per_row': int(bf_row.max()),
    'BF_max_nonzero_per_column': int(bf_col.max()),
    'six_FB_max_nonzero_per_row': int(fb_row.max()),
    'six_FB_max_nonzero_per_column': int(fb_col.max()),
    'charge_pairs': 528,
    'momenta': 11,
    'boson_output_grid': boson_grid,
    'fermion_output_grid': fermion_grid,
    'boson_exact_nonzero_input_product_contributions': sum(boson_products),
    'fermion_exact_nonzero_input_product_contributions': sum(fermion_products),
    'boson_max_contributions_per_charge_pair_momentum': max(boson_products),
    'fermion_max_contributions_per_charge_pair_momentum': max(fermion_products),
    'boson_dense_inner_multiplies': dense_boson_multiplies,
    'fermion_dense_inner_multiplies': dense_fermion_multiplies,
    'scope': 'input-product census only; not unique output cells, wall time, kernel benchmark or full closure replay',
}, indent=2, sort_keys=True))
