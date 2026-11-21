#!/usr/bin/env python3
"""Integer minor excluding the fixed s2 residual from 84p plus vector9 k5."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
STEM = 'coupled_vector_320_t4_s2_grade4_holdout'
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16), (16, 20), (20, 24),
          (24, 28), (28, 32))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_and_rows(matrix, prime):
    work = [[value % prime for value in row] for row in matrix]
    row_ids = list(range(len(work)))
    pivots = []
    height = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(height, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[height], work[pivot] = work[pivot], work[height]
        row_ids[height], row_ids[pivot] = row_ids[pivot], row_ids[height]
        inverse = pow(work[height][column], -1, prime)
        for i in range(height + 1, len(work)):
            if work[i][column]:
                factor = work[i][column] * inverse % prime
                work[i] = [(x - factor * y) % prime
                           for x, y in zip(work[i], work[height])]
        pivots.append(column)
        height += 1
        if height == len(work):
            break
    return height, row_ids[:height], pivots


def determinant_mod(matrix, prime):
    work = [[value % prime for value in row] for row in matrix]
    det = 1
    for k in range(len(work)):
        pivot = next((i for i in range(k, len(work)) if work[i][k]), None)
        assert pivot is not None
        if pivot != k:
            work[k], work[pivot] = work[pivot], work[k]
            det = -det
        value = work[k][k]
        det = det * value % prime
        inverse = pow(value, -1, prime)
        for i in range(k + 1, len(work)):
            if work[i][k]:
                factor = work[i][k] * inverse % prime
                work[i] = [(x - factor * y) % prime
                           for x, y in zip(work[i], work[k])]
    return det % prime


def main():
    residual_path = BASE / f'{STEM}_residual_v1.json'
    residual = json.loads(residual_path.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    keys = [tuple(row[:3]) for row in residual['residual_rows']]
    paths = [Path(__file__), residual_path]
    columns = []
    labels = []
    for start, stop in GROUPS:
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
            labels.append(f'old_k4_84p_copy{item["copy"]}')
    receipt_path = BASE / f'{STEM}_vector9_k5_v1.json'
    receipt = json.loads(receipt_path.read_text())
    assert receipt['passed'] and receipt['copies'] == 13
    payload_path = ROOT / receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    paths.extend((receipt_path, payload_path))
    with gzip.open(payload_path, 'rt') as handle:
        payload = json.load(handle)
    for item in payload['columns']:
        image = {tuple(row[:3]): row[3] for row in item['rows']}
        columns.append([image.get(key, 0) for key in keys])
        labels.append(f'vector_k5_vector9_copy{item["copy"]}')
    assert labels == ([f'old_k4_84p_copy{i}' for i in range(32)] +
                      [f'vector_k5_vector9_copy{i}' for i in range(13)])
    matrix = [[column[i] for column in columns] + [residual['residual_rows'][i][3]]
              for i in range(96)]
    ranks = {}
    for prime in (65521, 65537):
        left = rank_and_rows([row[:-1] for row in matrix], prime)[0]
        right = rank_and_rows(matrix, prime)[0]
        ranks[str(prime)] = [left, right]
        assert (left, right) == (45, 46)
    rank, indices, pivots = rank_and_rows(matrix, 65521)
    assert rank == 46 and pivots == list(range(46))
    minor = [matrix[i] for i in indices]
    determinant = determinant_mod(minor, 65521)
    assert determinant
    output = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-84p-vector9-minor-v1',
        'passed': True,
        'boundary': 'Excludes repair of this fixed 105-term fit by the 32 old k4 84p and 13 vector k5 vector9 channels on 96 grade-four holdout keys. Other channels and a joint refit remain open.',
        'column_labels': labels,
        'target_keys': 96,
        'ranks_image_augmented': ranks,
        'minor_rows': [list(keys[i]) for i in indices],
        'minor_matrix': minor,
        'minor_determinant_mod_65521': determinant,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    path = BASE / f'{STEM}_84p_vector9_minor_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'ranks': ranks, 'minor_mod_65521': determinant}))


if __name__ == '__main__':
    main()
