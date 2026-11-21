#!/usr/bin/env python3
"""Verify leading scalar rows lie in the exact relaxed obstruction rowspace."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def pair(value):
    return [value.numerator, value.denominator]


def solve(matrix, rhs):
    work = [row[:] + [value] for row, value in zip(matrix, rhs)]
    n = len(work)
    for index in range(n):
        pivot = next(row for row in range(index, n) if work[row][index])
        work[index], work[pivot] = work[pivot], work[index]
        scale = work[index][index]
        work[index] = [value / scale for value in work[index]]
        for row in range(n):
            if row != index:
                scale = work[row][index]
                work[row] = [value - scale * other
                             for value, other in zip(work[row], work[index])]
    return [work[index][-1] for index in range(n)]


def main():
    exact_path = BASE / 'theta12_six_full_relaxed_exact_quotient_v1.json'
    scalar_path = BASE / 'theta12_j6_j8_whole38_exact_selected_kernel_v1.json'
    exact = json.loads(exact_path.read_text())
    scalar = json.loads(scalar_path.read_text())
    assert exact['passed'] and scalar['passed']
    dual = [[Fraction(*entry) for entry in row]
            for row in exact['four_dual_source_responses']]
    source_scalar = [[Fraction(*entry) for entry in row]
                     for label, row in zip(scalar['free_source_labels'],
                                           scalar['j7_j8_scalar_responses'])
                     if 44 <= label <= 49]
    assert len(dual) == 4 and all(len(row) == 6 for row in dual)
    assert len(source_scalar) == 6 and all(len(row) == 4 for row in source_scalar)
    scalar_rows = [[source_scalar[column][row] for column in range(6)]
                   for row in range(4)]
    pivot_columns = [0, 3, 4, 5]
    coefficients = []
    for row in scalar_rows:
        matrix = [[dual[index][column] for index in range(4)]
                  for column in pivot_columns]
        values = solve(matrix, [row[column] for column in pivot_columns])
        assert all(sum(values[index] * dual[index][column]
                       for index in range(4)) == row[column]
                   for column in range(6))
        coefficients.append(values)
    assert sum(any(value for value in row) for row in scalar_rows) == 2
    receipt = {
        'schema': 'strict330-six-scalar-dual-rowspace-v1',
        'passed': True,
        'scope': 'On the six saved theta10 source lines, all four leading L330 j7/j8 scalar coordinate rows are exact rational combinations of the four relaxed first-lift obstruction pullbacks. This is not an intrinsic Fhat or physical-head statement, and does not cover other source lines.',
        'source_labels': list(range(44, 50)),
        'pivot_source_columns': pivot_columns,
        'scalar_rows': [[pair(value) for value in row] for row in scalar_rows],
        'obstruction_rows': [[pair(value) for value in row] for row in dual],
        'scalar_from_obstruction': [[pair(value) for value in row]
                                    for row in coefficients],
        'bindings': {str(path.relative_to(ROOT)): digest(path)
                     for path in (exact_path, scalar_path, Path(__file__))},
    }
    path = BASE / 'theta12_six_scalar_dual_rowspace_v1.json'
    path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(path.relative_to(ROOT), digest(path))


if __name__ == '__main__':
    main()
