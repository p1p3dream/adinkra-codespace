#!/usr/bin/env python3
"""Exact first lift of the scalar-positive seed along the opposite null ray."""

import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as witness
import direct_splitting_coupled_vector_320_theta4_joint_rank_v1 as joint
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_scalar_gate as scalar

OUT = joint.BASE / 'coupled_vector_320_theta2_transverse_first_lift_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rank_receipt = json.loads(joint.OUT.read_text())
    low_receipt = json.loads(low.OUT.read_text())
    first = json.loads(witness.OUT.read_text())
    assert rank_receipt['passed'] and first['passed']
    assert low_receipt['kernel_L330_values'][0] == [2112, 0]
    fourform, vector, old_labels, vector_labels, _ = joint.build()
    columns = fourform + vector
    selected = rank_receipt['selected_column_ids']
    rank, rows = old.rank_mod([columns[j] for j in selected], 65521)
    assert rank == len(rows) == len(selected) == 28
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    leading = lift.source_matrices(low.channel_sources(g, c, h),
                                   low_receipt['kernel_basis'][0])
    _, defect = lift.defect(leading, gamma, c, metric, dual_gamma, c @ g[6])
    matrix = [[columns[j].get(key, (0, 0))[component] for j in selected]
              for key, component in rows]
    rhs = [-defect.get(key, (0, 0))[component] for key, component in rows]
    coefficients = witness.solve(matrix, rhs)
    support = set(defect)
    for j, value in zip(selected, coefficients):
        if value:
            support.update(columns[j])
    for key in support:
        for component in (0, 1):
            residual = Fraction(defect.get(key, (0, 0))[component])
            residual += sum(value * columns[j].get(key, (0, 0))[component]
                            for j, value in zip(selected, coefficients) if value)
            assert residual == 0, (key, component, residual)
    terms = [[j, value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-transverse-first-lift-v1',
        'passed': True,
        'leading_L330_scalar': [2112, 0],
        'opposite_null_momentum': 'c Gamma_w1',
        'nonzero_correction_terms': terms,
        'correction_column_labels': old_labels + vector_labels,
        'vector_terms': sum(j >= len(fourform) for j, _, _ in terms),
        'full_target_coordinate_keys_checked': len(support),
        'full_real_and_imaginary_residual_zero': True,
        'polynomial_consequence': ('The v1 and w1 first-order corrections may be '
                                   'combined linearly for p(s)=v1+s w1, because '
                                   'the momentum defect is linear in p and the '
                                   'ordinary derivative correction image is '
                                   'momentum-independent.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (joint.OUT, low.OUT, witness.OUT, Path(__file__))},
        'boundary': ('This is a first-order transverse-momentum deformation '
                     'of one fixed-null projected 320 source. It does not '
                     'extend the third-order fixed-null lift through s, '
                     'impose C_sigma, compute intrinsic Fhat, or establish '
                     'a physical quotient.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'vector_terms': report['vector_terms'],
                      'target_keys': len(support)}))


if __name__ == '__main__':
    main()
