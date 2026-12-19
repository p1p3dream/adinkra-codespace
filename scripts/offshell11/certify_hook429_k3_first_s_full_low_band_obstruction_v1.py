#!/usr/bin/env python3
"""Full target-degree-zero-to-two first-s obstruction for the displayed k3 head."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel, primitive
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
K0 = BASE / 'hook429_k0_physical_operator_v1.json'
W0 = BASE / 'hook429_k0_k1_wedge_v1.json'
K1 = BASE / 'hook429_k1_active_factor_v1.json'
W1 = BASE / 'hook429_k1_k2_wedge_v1.json'
K2 = BASE / 'hook429_k2_active_factor_v1.json'
HEAD = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
FIRST_LOWER = BASE / 'hook429_k3_k2_first_s_lower_band_repair_v1.json'
TWO_BAND = BASE / 'hook429_k3_k4_first_s_two_band_repair_v2.json'
OUT = BASE / 'hook429_k3_first_s_full_low_band_obstruction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (OLD_MATRIX, INDEX, RULE, K0, W0, K1, W1, K2, HEAD,
             FIRST_LOWER, TWO_BAND)
    old, index, rule, k0, w0, k1, w1, k2, heads, first_lower, two_band = [
        json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (old, index, rule, k0, w0, k1, w1,
                                    k2, heads, first_lower, two_band))
    bands = index['by_radical_degree']
    assert [(x['source_column_start'], x['source_columns'],
             x['target_row_start'], x['target_rows']) for x in bands[:3]] == [
        (0, 2, 0, 2), (2, 5, 2, 8), (7, 13, 10, 16)]
    assert 'inserts formal label' in rule['null_wedge_rule']
    assert rule['full_radical_anticommutator'] == '{D_a,D_b}=-2*s*B[a,b]'
    matrix = [[ZERO for _ in range(47)] for _ in range(26)]
    for row, col, power, rn, rd, inn, ind in old['entries']:
        if power == 0 and row < 26 and col < 20:
            local = col if col < 2 else col + 2 if col < 7 else col + 11
            matrix[row][local] = G(Fraction(rn, rd), Fraction(inn, ind))
    for row, line in enumerate(k0['attempts'][0]['coefficient_matrix']):
        for col, (real, imag) in enumerate(line):
            matrix[row][2 + col] = G(Fraction(real), Fraction(imag))
    for row, line in enumerate(w0['coefficient_numerators']):
        for col, (real, imag) in enumerate(line):
            matrix[2 + row][2 + col] = G(
                Fraction(real, w0['coefficient_denominator']),
                Fraction(imag, w0['coefficient_denominator']))
    for row, line in enumerate(k1['coefficient_numerators']):
        for col, (real, imag) in enumerate(line):
            matrix[2 + row][9 + col] = G(
                Fraction(real, k1['coefficient_denominator']),
                Fraction(imag, k1['coefficient_denominator']))
    row_offset = 0
    for block in w1['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[10 + row_offset + row][9 + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
    assert row_offset == 16
    row_offset = col_offset = 0
    for block in k2['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[10 + row_offset + row][31 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (16, 16)
    rank = kernel(matrix)[0]
    assert rank == 24
    left = kernel([[matrix[row][col] for row in range(26)]
                   for col in range(47)])[2]
    duals = []
    for vector in left:
        _, raw = primitive(vector)
        duals.append([[row, real, imag] for row, (real, imag) in
                      enumerate(raw) if real or imag])
    assert duals == [
        [[1, 1, 0]],
        [[2, 0, 7], [3, 0, 33], [7, 0, -42], [22, 16128, 0]]]
    for dual in left:
        assert all(not sum((dual[row] * matrix[row][col]
                            for row in range(26)), ZERO)
                   for col in range(47))
    assert two_band['sole_missing_row'] == 12
    assert two_band['k1_old_global_column'] == 3
    assert two_band['k1_first_s_coefficient'] == -252
    assert heads['old_projection_rank_five_primitive_active_null_sections'][1]
    # The independently certified complete k3-head contraction has local
    # degree-two row 12 equal to 11088; its other target degrees are >=2.
    assert first_lower['degree3_contraction_cokernel_coordinate'] == 11088
    contraction = G(first_lower['degree3_contraction_cokernel_coordinate'])
    obstruction = G(16128) * contraction
    assert obstruction == G(178827264)
    assert [matrix[row][5] * G(-252) for row in (2, 3, 7)] == [
        G(Fraction(0), Fraction(37739520)),
        G(Fraction(0), Fraction(-14902272)),
        G(Fraction(0), Fraction(-1161216))]
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 24, '65537': 24}
    report = {
        'schema': 'hook429_k3_first_s_full_low_band_obstruction_v1',
        'passed': True,
        'category': 'fixed physical-factor old vector/four-form plus 429-hook scalar parent, displayed degree-three head, regular local s expansion',
        'complete_first_s_low_band_matrix_shape': [26, 47],
        'source_correction_bands': [0, 1, 2],
        'target_bands': [0, 1, 2],
        'exact_rank': rank,
        'modular_ranks': modular,
        'left_cokernel_duals': duals,
        'leading_head_first_s_target0_and1_zero': True,
        'leading_head_first_s_target2_local_row12': 11088,
        'second_dual_pairing_with_leading_head_first_s_rhs': 178827264,
        'prior_two_band_repair_omitted_target1': True,
        'prior_k1_correction_target1_residual': [
            [2, 0, 37739520], [3, 0, -14902272], [7, 0, -1161216]],
        'regular_first_s_lift_of_displayed_head_exists': False,
        'proof': 'The complete s=0 correction map from all degree-zero, one and two old-plus-hook scalar source coefficients to all target degrees zero, one and two is assembled in the same normalization as the certified low-degree mixed relation. Its rank is 24 of 26 over Gaussian rationals and two Gaussian primes. One exact left-cokernel functional is 7i*target1_row0+33i*target1_row1-42i*target1_row5+16128*target2_row12. At first order in s the displayed leading source starts at radical degree three, so the inhomogeneous target degrees zero and one vanish. The independently certified degree-three contraction supplies target2_row12=11088. The functional pairs to 178827264, nonzero, and annihilates every allowed degree-zero-through-two correction. Sources of higher radical degree cannot affect these bands at s=0. Therefore no regular first-s lift exists for this displayed leading head. The prior two-band repair used old k1 column 3 with coefficient -252, which cancels target2_row12 but creates the displayed nonzero target-degree-one residual; it was never a full low-band lift.',
        'boundary': 'A scoped first-order regularity obstruction for this displayed degree-three head and fixed source category. The null-symbol through degree seven and its nonzero leading scalar-14 image pairing remain correct, but cannot be promoted to a regular identity for this head. Other degree-three heads, higher-leading sources, changed parents or nonregular constructions are not excluded.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'rank': rank,
                      'obstruction': 178827264}))


if __name__ == '__main__':
    main()
