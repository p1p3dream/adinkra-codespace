#!/usr/bin/env python3
"""Exact holdout obstruction for the old k4 84p copies 24 through 31."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
STEM = 'coupled_vector_320_t4_s2_grade4_holdout'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_rows(matrix, prime):
    basis = []
    chosen = []
    for index, row in enumerate(matrix):
        vector = [x % prime for x in row]
        for pivot, old in basis:
            if vector[pivot]:
                factor = vector[pivot]
                vector = [(x - factor * y) % prime for x, y in zip(vector, old)]
        pivot = next((j for j, x in enumerate(vector) if x), None)
        if pivot is None:
            continue
        inverse = pow(vector[pivot], -1, prime)
        vector = [(x * inverse) % prime for x in vector]
        basis.append((pivot, vector))
        basis.sort()
        chosen.append(index)
        if len(chosen) == len(row):
            break
    return chosen


def determinant_bareiss(matrix):
    work = [row[:] for row in matrix]
    n = len(work)
    sign = 1
    last = 1
    for k in range(n - 1):
        if not work[k][k]:
            pivot = next((i for i in range(k + 1, n) if work[i][k]), None)
            if pivot is None:
                return 0
            work[k], work[pivot] = work[pivot], work[k]
            sign = -sign
        current = work[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = work[i][j] * current - work[i][k] * work[k][j]
                assert numerator % last == 0
                work[i][j] = numerator // last
            work[i][k] = 0
        last = current
    return sign * work[-1][-1]


def main():
    defect_path = BASE / f'{STEM}_residual_v1.json'
    defect = json.loads(defect_path.read_text())
    assert defect['passed'] and len(defect['residual_rows']) == 96
    keys = [tuple(row[:3]) for row in defect['residual_rows']]
    paths = [defect_path, Path(__file__)]
    columns = []
    for start, stop in ((24, 28), (28, 32)):
        receipt_path = BASE / f'{STEM}_k4_84_84p_{start}_{stop}_v1.json'
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed'] and receipt['copies'] == list(range(start, stop))
        payload_path = ROOT / receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        paths.extend((receipt_path, payload_path))
        with gzip.open(payload_path, 'rt') as handle:
            payload = json.load(handle)
        for item in payload['columns']:
            assert item['integer_source_scale'] == 2
            image = {tuple(row[:3]): row[3] for row in item['rows']}
            columns.append([image.get(key, 0) for key in keys])
    assert len(columns) == 8
    matrix = [[column[i] for column in columns] + [defect['residual_rows'][i][3]]
              for i in range(len(keys))]
    prime = 65521
    indices = independent_rows(matrix, prime)
    assert len(indices) == 9
    minor = [matrix[i] for i in indices]
    determinant = determinant_bareiss(minor)
    assert determinant and determinant % prime
    output = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-84p-minor-v1',
        'passed': True,
        'branch': 'old-k4-84p',
        'copies': list(range(24, 32)),
        'selected_component': 'real',
        'source_scale_each_column': 2,
        'residual_scale': defect['integer_source_multiplier'],
        'rows_checked': len(keys),
        'minor_rows': [list(keys[i]) for i in indices],
        'minor_matrix': minor,
        'minor_determinant': determinant,
        'minor_determinant_mod_65521': determinant % prime,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'boundary': 'Excludes cancellation of this fixed candidate residual by only the eight old k4 84p copies 24-31 on 96 selected grade-four holdout keys. Other channels and refits remain open.',
    }
    path = BASE / f'{STEM}_84p_minor_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'determinant_mod_65521': determinant % prime}))


if __name__ == '__main__':
    main()
