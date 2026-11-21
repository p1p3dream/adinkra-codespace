#!/usr/bin/env python3
"""Exact old-k5 36 screen on eight new s3 grade-four witnesses."""

import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s3_grade34_full_selected_candidate_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_first8_k5_36_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def modular_rank(matrix, prime):
    rows = [[value % prime for value in row] for row in matrix]
    rank = 0
    for column in range(len(rows[0])):
        pivot = next((row for row in range(rank, len(rows))
                      if rows[row][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inverse = pow(rows[rank][column], -1, prime)
        rows[rank] = [(value * inverse) % prime for value in rows[rank]]
        for row in range(len(rows)):
            if row == rank or not rows[row][column]:
                continue
            factor = rows[row][column]
            rows[row] = [(value - factor * pivot_value) % prime
                         for value, pivot_value in zip(rows[row], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def exact_solve(matrix, rhs):
    width = len(matrix[0])
    rows = [[Fraction(value) for value in row] + [Fraction(rhs[index])]
            for index, row in enumerate(matrix)]
    pivots = []
    rank = 0
    for column in range(width):
        pivot = next((row for row in range(rank, len(rows))
                      if rows[row][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        divisor = rows[rank][column]
        rows[rank] = [value / divisor for value in rows[rank]]
        for row in range(len(rows)):
            if row == rank or not rows[row][column]:
                continue
            factor = rows[row][column]
            rows[row] = [value - factor * pivot_value
                         for value, pivot_value in zip(rows[row], rows[rank])]
        pivots.append(column)
        rank += 1
        if rank == len(rows):
            break
    consistent = all(any(row[:width]) or not row[width] for row in rows)
    if not consistent:
        return pivots, None
    solution = [Fraction(0)] * width
    for row, column in enumerate(pivots):
        solution[column] = rows[row][width]
    assert all(sum(value * weight for value, weight in zip(line, solution)) == target
               for line, target in zip(matrix, rhs))
    return pivots, solution


def main():
    assert not OUT.exists()
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and not residual['exact_zero']
    assert residual['nonzero_by_grade'] == {'3': 0, '4': 312529}
    witness_rows = residual['first_nonzero']
    assert len(witness_rows) == 8
    keys = [tuple(row[:3]) for row in witness_rows]
    rhs = [-row[3 + component] for row in witness_rows for component in range(2)]
    labels, scales, columns = [], [], []
    bindings = {Path(__file__), RESIDUAL}
    for path in sorted(BASE.glob('coupled_vector_320_t4_s3_first8_old_k5_36_*_v1.json')):
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['branch'] == '36'
        assert receipt['target_keys'] == len(keys)
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            for item in json.load(handle)['columns']:
                image = {tuple(row[:3]): tuple(row[3:]) for row in item['rows']}
                assert set(image) <= set(keys)
                labels.append(f'old_k5_36_copy{item["copy"]}')
                scales.append(item['integer_source_scale'])
                columns.append([image.get(key, (0, 0))[component]
                                for key in keys for component in range(2)])
    assert len(columns) == len(labels) == len(scales) == 24
    assert len(set(labels)) == 24
    matrix = [list(row) for row in zip(*columns)]
    modular = {str(prime): {
        'image': modular_rank(matrix, prime),
        'augmented': modular_rank([line + [target]
                                   for line, target in zip(matrix, rhs)], prime),
    } for prime in (65521, 65537)}
    pivots, solution = exact_solve(matrix, rhs)
    terms = [] if solution is None else [
        {'label': labels[index],
         'integer_scaled_image_coefficient': [value.numerator, value.denominator],
         'abstract_source_coefficient': [
             (value * scales[index] / residual['integer_source_multiplier']).numerator,
             (value * scales[index] / residual['integer_source_multiplier']).denominator],
         'integer_source_scale': scales[index]}
        for index, value in enumerate(solution) if value]
    report = {
        'schema': 'coupled-vector-320-t4-s3-first8-k5-36-screen-v1',
        'passed': True,
        'target_keys': len(keys),
        'target_components': len(rhs),
        'source_columns': len(columns),
        'nonzero_columns': sum(any(column) for column in columns),
        'modular_ranks': modular,
        'exact_image_rank': len(pivots),
        'exact_consistent': solution is not None,
        'pivot_labels': [labels[index] for index in pivots],
        'terms': terms,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Exact correction on eight s3 grade-four witnesses only. '
                     'No other selected row, full-target, source-constraint '
                     'or irreducibility conclusion.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': modular, 'exact_rank': len(pivots),
                      'consistent': solution is not None, 'terms': len(terms)}))


if __name__ == '__main__':
    main()
