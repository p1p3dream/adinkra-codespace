#!/usr/bin/env python3
"""Necessary radical-zero theta7 screen on all old k0/k1 theta8 channels."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
IMAGE = BASE / 'coupled_third_old_theta8_k0k1_selected_image_v1.json'
IMAGE_PAYLOAD = BASE / 'coupled_third_old_theta8_k0k1_selected_image_sparse_v1.json.gz'
DEFECT = BASE / 'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_vector_320_theta2_third_j0_old_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns, prime):
    basis = {}
    for column in columns:
        vector = {(key, component): value % prime
                  for key, pair in column.items()
                  for component, value in enumerate(pair) if value % prime}
        while vector:
            pivot = min(vector)
            prior = basis.get(pivot)
            if prior is None:
                inv = pow(vector[pivot], -1, prime)
                basis[pivot] = {key: value*inv % prime
                                for key, value in vector.items()}
                break
            factor = vector[pivot]
            vector = {key: (vector.get(key, 0)-factor*prior.get(key, 0)) % prime
                      for key in set(vector)|set(prior)}
            vector = {key: value for key, value in vector.items() if value}
    return len(basis)


def main():
    assert not OUT.exists()
    receipt = json.loads(IMAGE.read_text())
    assert receipt['passed'] and sha(IMAGE_PAYLOAD) == receipt['payload_sha256']
    with gzip.open(IMAGE_PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in item['rows']
                if mask & 0xffff == 0}
               for item in data['columns']]
    assert len(columns) == 18
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows if mask & 0xffff == 0}
    assert len(defect) == 839
    results = {}
    for prime in (65521, 65537):
        old_rank = rank(columns, prime)
        augmented = rank(columns+[defect], prime)
        results[str(prime)] = {'old_rank': old_rank,
                               'with_fixed_defect_rank': augmented,
                               'new_direction': augmented-old_rank}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-third-j0-old-screen-v1',
        'passed': True,
        'complete_old_k0k1_source_columns': len(columns),
        'fixed_defect_selected_radical_zero_keys': len(defect),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (IMAGE, IMAGE_PAYLOAD, DEFECT, Path(__file__))},
        'boundary': ('Sampled radical-zero necessary gate for one fixed '
                     'third-order defect against all old four-form k0/k1 '
                     'theta8 corrections. Vector theta8 corrections, '
                     'off-sample rows and earlier correction freedom are '
                     'not included; no coupled-parent no-go follows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'results': results}))


if __name__ == '__main__':
    main()
