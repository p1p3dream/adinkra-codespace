#!/usr/bin/env python3
"""Exact 56-complex-coordinate rank for all k3/type126 theta10 correction columns."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
TARGET = BASE / 'theta9_pair_j3_128.json'
ADJOINT = BASE / 'theta10_adjoint_k3_126_j3_128_validation.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns):
    pivots = {}
    independent = []
    for index, column in enumerate(columns):
        row = {i: x for i, x in enumerate(column) if x}
        while row:
            lead = min(row)
            old = pivots.get(lead)
            if old is None:
                scale = row[lead]
                pivots[lead] = {i: x / scale for i, x in row.items()}
                independent.append(index)
                break
            scale = row[lead]
            row = {i: row.get(i, 0) - scale * old.get(i, 0)
                   for i in set(row) | set(old)}
            row = {i: x for i, x in row.items() if x}
    return len(pivots), independent


def solve_square(matrix, rhs):
    width = len(rhs)
    rows = [list(row) + [rhs[i]] for i, row in enumerate(matrix)]
    for column in range(width):
        pivot = next((i for i in range(column, width) if rows[i][column]), None)
        if pivot is None:
            raise AssertionError('singular square matrix')
        rows[column], rows[pivot] = rows[pivot], rows[column]
        factor = rows[column][column]
        rows[column] = [value / factor for value in rows[column]]
        for i in range(width):
            if i == column or not rows[i][column]:
                continue
            factor = rows[i][column]
            rows[i] = [a - factor * b for a, b in zip(rows[i], rows[column])]
    return [row[-1] for row in rows]


def encode(x):
    return [x.numerator, x.denominator]


def main():
    target = json.loads(TARGET.read_text())
    adjoint = json.loads(ADJOINT.read_text())
    if not target['passed']:
        raise AssertionError('target receipt')
    if not adjoint['passed'] or adjoint['copies'] != list(range(23)):
        raise AssertionError('complete adjoint receipt')
    defect = [Fraction(x) for pair in target['projected_momentum_values'] for x in pair]
    if len(defect) != 112:
        raise AssertionError('target width')
    columns = []
    bindings = {str(TARGET.relative_to(ROOT)): sha(TARGET),
                str(ADJOINT.relative_to(ROOT)): sha(ADJOINT)}
    summary = []
    for copy in range(23):
        values = adjoint['projected_d0_values_rational_pairs'][copy]
        column = [Fraction(*number) for pair in values for number in pair]
        if len(column) != 112:
            raise AssertionError('column width')
        columns.append(column)
        summary.append({'copy': copy, 'nonzero_real_imag_rows': sum(bool(x) for x in column)})
    source_rank, independent = rank(columns)
    augmented_rank, _ = rank(columns + [defect])
    basis = [columns[i] for i in independent]
    _, pivot_rows = rank([[column[row] for column in basis] for row in range(112)])
    pivot_rows = pivot_rows[:source_rank]
    if len(pivot_rows) != source_rank:
        raise AssertionError('row rank')
    separator = None
    if augmented_rank > source_rank:
        square = [[basis[j][i] for j in range(source_rank)] for i in pivot_rows]
        coeffs = solve_square(square, [defect[i] for i in pivot_rows])
        target_row = next(i for i in range(112)
                          if defect[i] != sum(coeffs[j] * basis[j][i] for j in range(source_rank)))
        dual = solve_square([[basis[j][i] for i in pivot_rows]
                             for j in range(source_rank)],
                            [basis[j][target_row] for j in range(source_rank)])
        functional = {target_row: Fraction(1)}
        for i, value in zip(pivot_rows, dual):
            functional[i] = functional.get(i, 0) - value
        functional = {i: x for i, x in functional.items() if x}
        if any(sum(value * column[i] for i, value in functional.items())
               for column in columns):
            raise AssertionError('separator source residual')
        response = sum(value * defect[i] for i, value in functional.items())
        if not response:
            raise AssertionError('separator defect response')
        separator = {'rows': [[i, *encode(value)] for i, value in sorted(functional.items())],
                     'defect_response': encode(response)}
    report = {'schema': 'direct-splitting-fourform330-theta10-k3-126-combined-rank-v1',
              'passed': True, 'source_columns': 23, 'target_real_imag_rows': 112,
              'source_rank': source_rank, 'augmented_rank': augmented_rank,
              'independent_source_copies': independent, 'source_pivot_rows': pivot_rows,
              'exact_left_separator': separator, 'per_copy': summary,
              'bindings': bindings,
              'boundary': 'Complete k3/type126 source subfamily on j3/type128 target, '
                          'using adjoint lowering validated against direct physical transport. '
                          'Other theta10 source families remain open; augmentation here cannot '
                          'exclude correction by the full 444-channel source space.'}
    out = BASE / 'theta10_k3_126_all23_j3_128_rank.json'
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'rank': source_rank, 'augmented_rank': augmented_rank,
                      'separator_rows': len(separator['rows']) if separator else 0}), flush=True)


if __name__ == '__main__':
    main()
