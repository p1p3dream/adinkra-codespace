#!/usr/bin/env python3
"""Exact first-order degree-two lower-band repair for one mixed k3 head."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel
from certify_hook429_k3_k4_first_symbol_lift_v1 import right_solve
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k2_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_full_scalar_wedge_k1_k2_v1.json'
OLD_CONTRACTION = OLD / 'coupled_vector_320_full_scalar_contraction_k3_k2_v1.json'
HOOK_CONTRACTION = BASE / 'hook429_k3_targeted_k2_contraction_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
K3_SEAL = BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
COKERNEL = BASE / 'hook429_k2_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_k2_first_s_lower_band_repair_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_channel(channel):
    return [G(Fraction(value, channel['denominator']))
            for value in channel['numerator']]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, OLD_CONTRACTION,
             HOOK_CONTRACTION, OLD_NORMAL, K3_SEAL, HEADS, COKERNEL)
    data = [json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in data)
    old_active, hook_active, old_wedge, old_contraction, \
        hook_contraction, old_normal, k3_seal, heads, cokernel = data
    matrix = [[ZERO for _ in range(29)] for _ in range(16)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 10 <= row < 26 and 7 <= col < 20:
            matrix[row - 10][col - 7] = G(
                Fraction(real, denominator),
                Fraction(imaginary, denominator))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                matrix[row_offset + row][13 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert row_offset == col_offset == 16
    assert kernel(matrix)[0] == cokernel['exact_rank'] == 15
    assert all(not value for value in matrix[12])
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in old_normal['primitive_source_scales_k0_k4']}
    hook_scales = [Fraction(*pair) for pair in
                   k3_seal['hook_primitive_to_unit_highest']]
    candidate = heads['old_projection_rank_five_primitive_active_null_sections'][1]
    hook_columns = {line['hook_k3_local_column']: line['channels']
                    for line in hook_contraction['targeted_columns']}
    contraction = [ZERO] * 16
    for col, real, imaginary in candidate['old_coefficients']:
        channels = old_contraction['source_column_coordinates_by_radical_type'][col - 20]
        vector = [value for channel in channels for value in read_channel(channel)]
        assert len(vector) == 16
        factor = G(Fraction(real), Fraction(imaginary)) / G(old_scales[col])
        contraction = [a + factor * b for a, b in zip(contraction, vector)]
    for local, real, imaginary in candidate['hook_k3_local_coefficients']:
        vector = [value for channel in hook_columns[local]
                  for value in read_channel(channel)]
        assert len(vector) == 16
        factor = G(Fraction(real), Fraction(imaginary)) / G(hook_scales[local])
        contraction = [a + factor * b for a, b in zip(contraction, vector)]
    assert contraction[12] == G(11088)
    old_k1_col3 = [value for channel in old_wedge[
        'source_column_coordinates_by_radical_type'][1]
                   for value in read_channel(channel)]
    assert len(old_k1_col3) == 16 and old_scales[3] == 1
    assert old_k1_col3[12] == G(44)
    k1_coefficient = G(-252)
    residual = [a + k1_coefficient * b
                for a, b in zip(contraction, old_k1_col3)]
    assert not residual[12]
    rows = [row for i, row in enumerate(matrix) if i != 12]
    rhs = [-value for i, value in enumerate(residual) if i != 12]
    correction, pivots = right_solve(rows, rhs)
    assert all(not value for value in [
        residual[i] + sum((matrix[i][j] * correction[j]
                           for j in range(29)), ZERO)
        for i in range(16)])
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert rank_mod(matrix, prime, imaginary_unit) == 15
        assert rank_mod([old_k1_col3[j:j+1] + matrix[j]
                         for j in range(16)], prime, imaginary_unit) == 16
        modular[str(prime)] = {'active': 15, 'with_old_k1_wedge': 16}
    report = {
        'schema': 'hook429_k3_k2_first_s_lower_band_repair_v1',
        'passed': True,
        'degree2_active_shape': [16, 29],
        'degree2_active_rank': 15,
        'degree2_active_plus_old_k1_wedge_rank': 16,
        'independent_modular_ranks': modular,
        'mixed_head_index': 1,
        'degree3_contraction_cokernel_coordinate': 11088,
        'old_k1_global_column': 3,
        'old_k1_first_s_coefficient': -252,
        'degree2_active_correction_support': sum(bool(z) for z in correction),
        'degree2_active_correction': [
            [col, z.r.numerator, z.r.denominator,
             z.i.numerator, z.i.denominator]
            for col, z in enumerate(correction) if z],
        'degree2_pivots': pivots,
        'complete_degree2_first_s_residual_zero': True,
        'proof': 'The sole degree-two active cokernel row receives 11088 from the displayed k3 head contraction. The archived old k1 source column 3 wedges into that row with coefficient 44, so its first-s coefficient -252 cancels the obstruction. The remaining 15 target rows are solved exactly by degree-two active corrections, with all 16 final residuals zero. Two Gaussian primes confirm that adjoining this k1 wedge raises the degree-two target rank from 15 to 16.',
        'boundary': 'Only the first-s degree-two target band is repaired. The added k1 and k2 source terms may generate target-degree-one, three, and higher residuals. The degree-four source correction, regular full-band lift, physical scalar image, C_sigma membership, gauge quotient and irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'active_correction_support': report[
                          'degree2_active_correction_support']}))


if __name__ == '__main__':
    main()
