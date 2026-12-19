#!/usr/bin/env python3
"""Exact scalar-positive first lift for the corrected coupled 320 parent."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_joint_rank_v1 as joint
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_scalar_gate as scalar

BASE = joint.BASE
OUT = BASE / 'coupled_vector_320_theta2_first_lift_witness_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(matrix, rhs):
    n = len(matrix)
    a = [[Fraction(x) for x in row]+[Fraction(rhs[i])]
         for i, row in enumerate(matrix)]
    assert all(len(row) == n+1 for row in a)
    for j in range(n):
        pivot = next((i for i in range(j, n) if a[i][j]), None)
        assert pivot is not None, j
        a[j], a[pivot] = a[pivot], a[j]
        scale = a[j][j]
        a[j] = [x/scale for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                factor = a[i][j]
                a[i] = [x-factor*y for x, y in zip(a[i], a[j])]
    assert all(a[i][j] == (1 if i == j else 0)
               for i in range(n) for j in range(n))
    return [row[-1] for row in a]


def main():
    assert not OUT.exists()
    rank_receipt = json.loads(joint.OUT.read_text())
    low_receipt = json.loads(low.OUT.read_text())
    assert rank_receipt['passed'] and rank_receipt['characteristic_zero_joint_rank'] == 28
    assert low_receipt['passed'] and low_receipt['kernel_L330_values'][0] == [2112, 0]
    fourform, vector, old_labels, new_labels, _ = joint.build()
    columns = fourform+vector
    selected = rank_receipt['selected_column_ids']
    assert len(selected) == 28
    rank, rows = old.rank_mod([columns[j] for j in selected], 65521)
    assert rank == len(rows) == 28
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    psource = low.channel_sources(g, c, h)
    leading = lift.source_matrices(psource, low_receipt['kernel_basis'][0])
    _, defect = lift.defect(leading, gamma, c, metric, dual_gamma, c@g[1])
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in selected] for key, component in rows]
    rhs = [-defect.get(key, (0, 0))[component] for key, component in rows]
    coefficients = solve(matrix, rhs)
    support = set(defect)
    for j, value in zip(selected, coefficients):
        if value:
            support.update(columns[j])
    nonzero_residual = []
    for key in support:
        for component in (0, 1):
            value = Fraction(defect.get(key, (0, 0))[component])
            value += sum(coefficient * columns[j].get(key, (0, 0))[component]
                         for j, coefficient in zip(selected, coefficients)
                         if coefficient)
            if value:
                nonzero_residual.append((key, component, value))
                if len(nonzero_residual) >= 5:
                    break
        if len(nonzero_residual) >= 5:
            break
    assert not nonzero_residual, nonzero_residual
    terms = [[j, value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-first-lift-witness-v1',
        'passed': True,
        'leading_fourform_kernel_index': 0,
        'leading_vector_coefficients': [0, 0, 0],
        'leading_L330_scalar': [2112, 0],
        'first_lift_correction_columns': len(columns),
        'selected_correction_basis_columns': selected,
        'correction_column_labels': old_labels+new_labels,
        'nonzero_correction_terms': terms,
        'nonzero_vector_correction_terms': sum(j >= 30 for j, _, _ in terms),
        'selected_equation_rows': len(rows),
        'full_target_coordinate_keys_checked': len(support),
        'full_real_and_imaginary_residual_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (joint.OUT, low.OUT, old.OUT, lift.OUT,
                               Path(__file__))},
        'boundary': ('A scalar-positive theta2 leading source has an exact '
                     'theta4 correction solving the first momentum-order '
                     'projected 320 equation at fixed nonzero null momentum '
                     'in the coupled vector/four-form parent. The next '
                     'momentum order, full superfield, gauge quotient and '
                     'off-shell closure remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms),
                      'vector_terms': report['nonzero_vector_correction_terms'],
                      'coordinates_checked': len(support)}))


if __name__ == '__main__':
    main()
