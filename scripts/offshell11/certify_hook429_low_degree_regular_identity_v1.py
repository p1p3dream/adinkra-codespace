#!/usr/bin/env python3
"""Seal the degree-zero/one mixed relation over the near-null parameter ring."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, add_block


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
NULL = BASE / 'hook429_low_degree_mixed_null_relation_v1.json'
CONTRACTION = BASE / 'hook429_k1_k0_contraction_v1.json'
OUT = BASE / 'hook429_low_degree_regular_identity_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old = json.loads(MATRIX.read_text())
    null = json.loads(NULL.read_text())
    contraction = json.loads(CONTRACTION.read_text())
    assert all(x['passed'] for x in (old, null, contraction))
    assert null['shape'] == [26, 18] and null['all_26_residuals_zero']
    assert contraction['shape'] == [2, 9]
    vector = [G(Fraction(r), Fraction(i)) for r, i in
              null['primitive_kernel_gaussian_integers']]
    matrix1 = [[ZERO for _ in range(18)] for _ in range(26)]
    powers = set()
    for row, col, power, rn, rd, inn, ind in old['entries']:
        if col >= 7:
            continue
        assert row < 26
        powers.add(power)
        if power == 1:
            matrix1[row][col] = matrix1[row][col] + G(
                Fraction(rn, rd), Fraction(inn, ind))
    assert powers == {0, 1}
    add_block(matrix1, 0, 9, contraction['coefficient_numerators'],
              contraction['coefficient_denominator'])
    first_order = [sum((matrix1[row][col] * vector[col]
                        for col in range(18)), ZERO) for row in range(26)]
    assert all(not z for z in first_order)
    assert any(vector[j] for j in range(7))
    assert any(vector[j] for j in range(7, 18))
    old_first_order = [sum((matrix1[row][col] * vector[col]
                            for col in range(7)), ZERO) for row in range(26)]
    hook_first_order = [sum((matrix1[row][col] * vector[col]
                             for col in range(7, 18)), ZERO) for row in range(26)]
    assert all(old_first_order[row] + hook_first_order[row] == ZERO
               for row in range(26))
    assert old_first_order[0] == G(Fraction(-8712))
    assert hook_first_order[0] == G(Fraction(8712))
    assert all(not z for z in old_first_order[1:])
    assert all(not z for z in hook_first_order[1:])
    report = {
        'schema': 'hook429_low_degree_regular_identity_v1',
        'passed': True,
        'near_null_parameter': 'p=v1+s*w1',
        'coefficient_ring': 'Q(i)[s]',
        'source_radical_degrees': [0, 1],
        'target_radical_degrees': [0, 1, 2],
        'matrix_shape': [26, 18],
        'source_gaussian_integers': null['primitive_kernel_gaussian_integers'],
        'zero_order_residual_nonzero_rows': 0,
        'first_order_residual_nonzero_rows': 0,
        'old_first_order_nonzero_rows': [i for i, z in enumerate(old_first_order) if z],
        'hook_first_order_nonzero_rows': [i for i, z in enumerate(hook_first_order) if z],
        'first_order_row0_old_and_hook': [-8712, 8712],
        'higher_s_powers_absent_by_regular_clifford_rule': True,
        'nonzero_old_source_at_s0': True,
        'proof': 'The complete degree-zero/one scalar operator has only constant active/wedge and s-linear contraction bands. The saved null relation annihilates the constant block on all 26 rows. This receipt verifies its coefficient of s vanishes exactly on all 26 rows. The source vector is constant in s, so it is a polynomial mixed identity on the full near-null chart.',
        'boundary': 'Regular mixed projected-constraint identity in the specified fixed physical-factor enlarged parent on the near-null chart. This is not an intrinsic Fhat or L330 physical readout, old C_sigma membership, incoming odd16 charge descent, gauge quotient, global momentum-polynomial section, off-shell action, or irreducibility theorem.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (MATRIX, NULL, CONTRACTION, Path(__file__),
                          Path(add_block.__code__.co_filename).resolve())},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'old_first_order_nonzero_rows': report[
                          'old_first_order_nonzero_rows'],
                      'hook_first_order_nonzero_rows': report[
                          'hook_first_order_nonzero_rows']}))


if __name__ == '__main__':
    main()
