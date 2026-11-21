#!/usr/bin/env python3
"""Screen all 32 old-k4 84p copies against the fixed s2 holdout residual."""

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


def independent_rows(matrix, prime):
    echelon = []
    chosen = []
    for index, row in enumerate(matrix):
        vector = [value % prime for value in row]
        for pivot, old in echelon:
            if vector[pivot]:
                factor = vector[pivot]
                vector = [(x - factor * y) % prime for x, y in zip(vector, old)]
        pivot = next((j for j, value in enumerate(vector) if value), None)
        if pivot is None:
            continue
        inverse = pow(vector[pivot], -1, prime)
        vector = [(x * inverse) % prime for x in vector]
        echelon.append((pivot, vector))
        echelon.sort()
        chosen.append(index)
    return chosen


def determinant_bareiss(matrix):
    work = [row[:] for row in matrix]
    sign, previous = 1, 1
    for k in range(len(work) - 1):
        if not work[k][k]:
            other = next((i for i in range(k + 1, len(work)) if work[i][k]), None)
            if other is None:
                return 0
            work[k], work[other] = work[other], work[k]
            sign = -sign
        pivot = work[k][k]
        for i in range(k + 1, len(work)):
            for j in range(k + 1, len(work)):
                numerator = work[i][j] * pivot - work[i][k] * work[k][j]
                assert numerator % previous == 0
                work[i][j] = numerator // previous
            work[i][k] = 0
        previous = pivot
    return sign * work[-1][-1]


def main():
    residual_path = BASE / f'{STEM}_residual_v1.json'
    residual = json.loads(residual_path.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    keys = [tuple(row[:3]) for row in residual['residual_rows']]
    paths = [Path(__file__), residual_path]
    columns = []
    copies = []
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
            image = {tuple(row[:3]): tuple(row[3:5]) for row in item['rows']}
            columns.append([image.get(key, (0, 0)) for key in keys])
            copies.append(item['copy'])
    assert copies == list(range(32))
    component_rows = [(key, component) for key in keys for component in (0, 1)]
    image_matrix = [[column[i][component] for column in columns]
                    for i in range(96) for component in (0, 1)]
    augmented = [row + [residual['residual_rows'][i][3 + component]]
                 for (i, component), row in
                 zip(((i, component) for i in range(96) for component in (0, 1)), image_matrix)]
    ranks = {}
    for prime in (65521, 65537):
        rank_image = len(independent_rows(list(map(list, zip(*image_matrix))), prime))
        rank_augmented = len(independent_rows(list(map(list, zip(*augmented))), prime))
        ranks[str(prime)] = [rank_image, rank_augmented]
    primary = 65521
    pivot_columns = independent_rows(list(map(list, zip(*image_matrix))), primary)
    cert_columns = pivot_columns + [32]
    restricted = [[row[j] for j in cert_columns] for row in augmented]
    pivot_rows = independent_rows(restricted, primary)
    assert len(pivot_rows) == ranks[str(primary)][1]
    minor = None
    if len(pivot_rows) == len(cert_columns):
        minor_matrix = [restricted[i] for i in pivot_rows]
        determinant = determinant_bareiss(minor_matrix)
        assert determinant and determinant % primary
        minor = {'rows': [[*component_rows[i][0], component_rows[i][1]] for i in pivot_rows],
                 'copies': [copies[j] for j in pivot_columns],
                 'matrix': minor_matrix, 'determinant': determinant,
                 'determinant_mod_65521': determinant % primary}
    output = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-84p-full-screen-v1',
        'passed': True,
        'copies': copies,
        'target_keys': 96,
        'scalar_rows': 192,
        'ranks_image_augmented': ranks,
        'exact_augmented_minor': minor,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'boundary': 'Screen of all old k4 84p copies against the fixed 105-term candidate on 96 grade-four holdout keys. Other channels, refits, and full targets remain open.',
    }
    path = BASE / f'{STEM}_84p_full_screen_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'ranks': ranks, 'exact_minor': minor is not None}))


if __name__ == '__main__':
    main()
