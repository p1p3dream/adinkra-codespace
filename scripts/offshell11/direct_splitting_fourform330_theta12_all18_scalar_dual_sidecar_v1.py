#!/usr/bin/env python3
"""Verify full 18-line scalar pullback and lower-correction grade contract."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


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


def rank(columns):
    pivots = {}
    selected = []
    for index, column in enumerate(columns):
        vector = column[:]
        for pivot in sorted(pivots):
            if vector[pivot]:
                scale = vector[pivot]
                vector = [value - scale * other
                          for value, other in zip(vector, pivots[pivot])]
        pivot = next((position for position, value in enumerate(vector)
                      if value), None)
        if pivot is not None:
            scale = vector[pivot]
            pivots[pivot] = [value / scale for value in vector]
            selected.append(index)
    return len(pivots), selected


def main():
    source_path = BASE / 'theta12_all18_complete_source_response_v1.json'
    relation_path = BASE / 'theta10_j0123_lift_relation_basis.json'
    selected_path = BASE / 'theta12_j6_j8_whole38_exact_selected_kernel_v1.json'
    quotient_path = BASE / 'theta12_six_full_relaxed_exact_quotient_v1.json'
    source = json.loads(source_path.read_text())
    relation = json.loads(relation_path.read_text())
    selected = json.loads(selected_path.read_text())
    quotient = json.loads(quotient_path.read_text())
    assert all(item['passed'] for item in (source, relation, selected, quotient))
    labels = source['source_labels']
    assert labels == selected['free_source_labels'] and len(labels) == 18
    dual = [[q(value) for value in row]
            for row in source['four_existing_dual_responses']]
    scalar = [[q(value) for value in row] for row in source['four_scalar_rows']]
    assert len(dual) == len(scalar) == 4
    _, pivot_labels = rank([[dual[row][column] for row in range(4)]
                            for column in range(18)])
    assert len(pivot_labels) == 4
    coefficients = []
    for row in scalar:
        matrix = [[dual[index][column] for index in range(4)]
                  for column in pivot_labels]
        values = solve(matrix, [row[column] for column in pivot_labels])
        assert all(sum(values[index] * dual[index][column]
                       for index in range(4)) == row[column]
                   for column in range(18))
        coefficients.append(values)
    lower = {}
    for label in labels:
        corrections = [(relation['correction_labels'][index], q(weight))
                       for index, weight in relation['fifty_joint_relations'][label]
                       if index < 249]
        assert all(grade <= 4 for (grade, _, _, _), _ in corrections)
        lower[str(label)] = {'terms': len(corrections),
                             'degrees': sorted(set(item[0][0] for item in corrections))}
    receipt = {'schema': 'strict330-theta10-all18-scalar-dual-v1',
               'passed': True, 'source_labels': labels,
               'pivot_source_columns': pivot_labels,
               'scalar_from_obstruction': [[pair(value) for value in row]
                                           for row in coefficients],
               'scalar_row_identity_checks': 4 * 18,
               'lower_source_specific_corrections': lower,
               'lower_correction_max_radical_degree': 4,
               'target_min_radical_degree': 6,
               'scope': 'On all 18 saved selected-kernel source representatives, each of the four L330 j7/j8 real-form scalar rows is an exact combination of four 513-correction-annihilating target dual pullbacks. Every source-specific theta12 correction in the earlier j0..3 relation basis has radical degree at most four and cannot reach the selected j6 or full j7..10 target. The 18 lines are explicit selected-kernel representatives, not a proven complete source kernel; no full lift, intrinsic Fhat or physical quotient is claimed.',
               'bindings': {str(path.relative_to(ROOT)): digest(path)
                            for path in (source_path, relation_path,
                                         selected_path, quotient_path,
                                         Path(__file__))}}
    output = BASE / 'theta12_all18_scalar_dual_rowspace_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output),
          [[str(value) for value in row] for row in coefficients])


if __name__ == '__main__':
    main()
