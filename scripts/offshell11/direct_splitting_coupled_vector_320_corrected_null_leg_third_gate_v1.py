#!/usr/bin/env python3
"""Replay the null-leg third-lift gate with the actual degree-two kernel basis."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_corrected_degree2_leading_gate_v1 as linear

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
MATRIX = BASE / 'coupled_vector_320_normalized_scalar_first64_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
RANKS = BASE / 'coupled_vector_320_fk_lowdegree_rank_audit_v2.json'
CORRECTION = BASE / 'coupled_vector_320_fk_degree2_old_kernel_correction_v1.json'
OLD = BASE / 'coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json'
OUT = BASE / 'coupled_vector_320_corrected_null_leg_third_gate_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rational(vector):
    return [[z.numerator, z.denominator] for z in vector]


def main():
    matrix = json.loads(MATRIX.read_text())
    index = json.loads(INDEX.read_text())['by_radical_degree']
    assert matrix['passed']
    assert json.loads(CORRECTION.read_text())['passed']
    entries = matrix['entries']
    active = [linear.extract(entries, index, k, k, 'active')
              for k in range(4)]
    wedge = [linear.extract(entries, index, k+1, k, 'wedge')
             for k in range(3)]
    ranks = [linear.rank(a) for a in active]
    assert ranks == [1, 5, 10, 17]
    null0 = linear.kernel(active[0])
    assert null0 == [[Fraction(0), Fraction(1)]]
    leader = null0[0]
    residual1 = linear.product(wedge[0], leader)
    assert linear.rank([row + [residual1[i]]
                        for i, row in enumerate(active[1])]) == 5
    correction1 = linear.solve(active[1], residual1)
    residual2 = [-value for value in linear.product(wedge[1], correction1)]
    assert linear.rank([row + [residual2[i]]
                        for i, row in enumerate(active[2])]) == 10
    correction2 = linear.solve(active[2], residual2)
    homogeneous2 = linear.kernel(active[2])
    assert len(homogeneous2) == 3
    certified = json.loads(RANKS.read_text())['blocks']
    certified_kernels = [certified[1]['primitive_kernel_basis'][0] + [0]*8]
    certified_kernels += [[0]*5 + x for x in certified[2]['primitive_kernel_basis']]
    assert linear.rank([list(row) for row in zip(*homogeneous2)]) == 3
    assert all(linear.product(active[2], vector) == [0]*16
               for vector in certified_kernels)
    image_homogeneous = [linear.product(wedge[2], vector)
                         for vector in homogeneous2]
    base = [row + [image[i] for image in image_homogeneous]
            for i, row in enumerate(active[3])]
    residual3 = linear.product(wedge[2], correction2)
    base_rank = linear.rank(base)
    augmented_rank = linear.rank([row + [residual3[i]]
                                  for i, row in enumerate(base)])
    assert base_rank == 18 and augmented_rank == 19
    separators = [linear.primitive(vector) for vector in linear.dual(base)
                  if linear.product([vector], residual3)[0]]
    separator = min(separators, key=lambda x: sum(bool(z) for z in x))
    pairing = linear.product([separator], residual3)[0]
    assert pairing
    assert all(linear.product([separator], row)[0] == 0
               for row in zip(*base))
    report = {
        'schema': 'coupled-vector-320-corrected-null-leg-third-gate-v1',
        'passed': True,
        'degree0_unique_null_leader': rational(leader),
        'active_ranks_degrees0_to3': ranks,
        'degree1_correction_imaginary_coefficients': rational(correction1),
        'degree2_correction_real_coefficients': rational(correction2),
        'actual_degree2_homogeneous_dimension': len(homogeneous2),
        'degree3_active_plus_homogeneous_rank': base_rank,
        'degree3_augmented_rank': augmented_rank,
        'third_lift_left_separator': separator,
        'third_lift_separator_pairing': [pairing.numerator, pairing.denominator],
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (MATRIX, INDEX, RANKS, CORRECTION, OLD,
                          Path(linear.__file__), Path(__file__))},
        'boundary': 'The unique degree-zero scalar null-leg leader has first and second special-fibre corrections but fails the third lift even after all three actual degree-two homogeneous kernel shifts. This repairs the archived completeness defect. It excludes that leading line, not the full coupled parent or irreducibility.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [base_rank, augmented_rank],
                      'separator_support': sum(bool(z) for z in separator),
                      'pairing': str(pairing)}))


if __name__ == '__main__':
    main()
