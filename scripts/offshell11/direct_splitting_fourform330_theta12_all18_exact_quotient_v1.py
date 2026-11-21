#!/usr/bin/env python3
"""Exact quotient of the 18 selected sources by all 513 corrections."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_six_relaxed_exact_v1 as six


def read(name):
    path = BASE / name
    value = json.loads(path.read_text())
    assert value['passed'], name
    return value


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def nullspace(rows, width):
    work = [row[:] for row in rows]
    pivot = 0
    columns = []
    for column in range(width):
        chosen = next((row for row in range(pivot, len(work))
                       if work[row][column]), None)
        if chosen is None:
            continue
        work[pivot], work[chosen] = work[chosen], work[pivot]
        scale = work[pivot][column]
        work[pivot] = [value / scale for value in work[pivot]]
        for row in range(len(work)):
            if row != pivot and work[row][column]:
                scale = work[row][column]
                work[row] = [value - scale * other
                             for value, other in zip(work[row], work[pivot])]
        columns.append(column)
        pivot += 1
        if pivot == len(work):
            break
    vectors = []
    for free in range(width):
        if free in columns:
            continue
        vector = [Fraction(0)] * width
        vector[free] = 1
        for row, column in enumerate(columns):
            vector[column] = -work[row][free]
        vectors.append(vector)
    return pivot, vectors


def main():
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    old = read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    checkpoint = read('theta12_six_full_j7_j8_append_checkpoint_v1.json')
    high = read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    missing = read('theta12_six_full_relaxed_complete_mod_v1.json')
    prior = read('theta12_six_full_relaxed_exact_quotient_v1.json')
    all18 = read('theta12_all18_complete_source_response_v1.json')
    scalar = read('theta12_all18_scalar_dual_rowspace_v1.json')
    old_columns = [[q(value) for value in row] +
                   [q(value) for value in append] + [Fraction(0)] * 156
                   for row, append in zip(old['nuisance_columns'],
                                          checkpoint['old_append'])]
    high_columns = [[q(value) for value in row[:428]] +
                    [q(value) for value in append] +
                    [q(value) for value in row[428:]]
                    for row, append in zip(high['highgrade_column_rows'],
                                           checkpoint['high_append'])]
    missing_columns = [[q(value) for value in row]
                       for row in missing['new_missing_columns']]
    corrections = old_columns + high_columns + missing_columns
    sources = [[q(value) for value in row]
               for row in all18['complete_source_columns']]
    assert len(corrections) == 513 and len(sources) == 18
    assert all(len(row) == 1172 for row in corrections + sources)
    rows = prior['pivot_target_rows']
    columns = prior['pivot_correction_columns']
    assert len(rows) == len(columns) == 420
    rest = [index for index in range(513) if index not in set(columns)]
    assert len(rest) == 93
    matrix = [[corrections[column][row] for column in columns] for row in rows]
    rhs_columns = [corrections[index] for index in rest] + sources
    rhs = [[column[row] for column in rhs_columns] for row in rows]
    input_path = BASE / 'theta12_all18_exact_quotient_input_v1.tsv'
    output_path = BASE / 'theta12_all18_exact_quotient_output_v1.tsv'
    six.write_problem(input_path, matrix, rhs)
    print('EXACT SOLVE INPUT', digest(input_path), '420x420+111', flush=True)
    solution = six.solve(input_path, output_path)
    print('EXACT SOLVE OUTPUT', digest(output_path), flush=True)
    # Independently certify the correction rank upper bound: every one of the
    # 93 nonpivot columns is exactly in the 420-column span on all 1172 rows.
    maximum_support = 0
    for rhs_index, original in enumerate(rhs_columns[:93]):
        active = [(columns[index], solution[index][rhs_index])
                  for index in range(420) if solution[index][rhs_index]]
        maximum_support = max(maximum_support, len(active))
        for row in range(1172):
            assert original[row] == sum(weight * corrections[column][row]
                                        for column, weight in active), (rhs_index, row)
    print('EXACT CORRECTION RANK', 420, 'MAX SPAN SUPPORT', maximum_support,
          flush=True)
    residual = []
    for rhs_index, original in enumerate(rhs_columns[93:], start=93):
        active = [(columns[index], solution[index][rhs_index])
                  for index in range(420) if solution[index][rhs_index]]
        residual.append([original[row] - sum(weight * corrections[column][row]
                                              for column, weight in active)
                         for row in range(1172)])
    rank, relations = nullspace([[column[row] for column in residual]
                                 for row in range(1172)], 18)
    assert rank + len(relations) == 18
    assert all(sum(weight * column[row]
                   for weight, column in zip(vector, residual)) == 0
               for vector in relations for row in range(1172))
    scalar_rows = [[q(value) for value in row]
                   for row in all18['four_scalar_rows']]
    assert all(sum(weight * scalar_rows[coordinate][index]
                   for index, weight in enumerate(vector)) == 0
               for vector in relations for coordinate in range(4))
    old_duals = [{int(row): q(value) for row, value in entries}
                 for entries in prior['four_dual_sparse_rows']]
    assert all(sum(weight * corrections[column][row]
                   for row, weight in dual.items()) == 0
               for dual in old_duals for column in range(513))
    report = {'schema': 'strict330-theta10-all18-relaxed-exact-quotient-v1',
              'passed': True, 'source_labels': all18['source_labels'],
              'target_real_rows': 1172, 'correction_columns': 513,
              'exact_correction_rank': 420,
              'nonpivot_correction_full_row_checks': 93 * 1172,
              'nonpivot_max_basis_support': maximum_support,
              'source_quotient_rank': rank,
              'source_quotient_kernel_dimension': len(relations),
              'source_quotient_kernel_vectors': [[pair(value) for value in row]
                                                 for row in relations],
              'kernel_full_row_zero_checks': len(relations) * 1172,
              'kernel_scalar_zero_checks': len(relations) * 4,
              'four_old_dual_correction_zero_checks': 4 * 513,
              'scope': 'Exact characteristic-zero 1172-row relaxed quotient for the 18 explicit saved selected-kernel source representatives and all 513 invariant correction directions. All 93 nonpivot correction columns are verified in the 420-pivot span on every target row, proving correction rank420 exactly. The source quotient and scalar-kernel conclusions concern only this 18-line span and this necessary target, not a full first lift, the entire theta10 source kernel, C_sigma, intrinsic Fhat or a physical quotient.',
              'bindings': {str((BASE / name).relative_to(ROOT)): digest(BASE / name)
                           for name in ('theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                        'theta12_six_full_j7_j8_append_checkpoint_v1.json',
                                        'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                        'theta12_six_full_relaxed_complete_mod_v1.json',
                                        'theta12_six_full_relaxed_exact_quotient_v1.json',
                                        'theta12_all18_complete_source_response_v1.json',
                                        'theta12_all18_scalar_dual_rowspace_v1.json')},
              'solver_input_sha256': digest(input_path),
              'solver_output_sha256': digest(output_path),
              'script_sha256': digest(Path(__file__))}
    path = BASE / 'theta12_all18_relaxed_exact_quotient_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(path.relative_to(ROOT), digest(path), rank, len(relations), flush=True)


if __name__ == '__main__':
    main()
