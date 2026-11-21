#!/usr/bin/env python3
"""Exact first-s two-band repair after killing the k5 active cokernel."""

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
FILES = {
    'old_active': OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json',
    'hook_k2_active': BASE / 'hook429_k2_active_factor_v1.json',
    'hook_k3_active': BASE / 'hook429_k3_active_factor_v1.json',
    'old_wedge_k1': OLD / 'coupled_vector_320_full_scalar_wedge_k1_k2_v1.json',
    'old_wedge_k2': OLD / 'coupled_vector_320_full_scalar_wedge_k2_k3_v1.json',
    'hook_wedge_k2': BASE / 'hook429_k2_k3_wedge_v1.json',
    'old_contraction_k3': OLD / 'coupled_vector_320_full_scalar_contraction_k3_k2_v1.json',
    'hook_contraction_k3': BASE / 'hook429_k3_targeted_k2_contraction_v1.json',
    'old_contraction_k4': OLD / 'coupled_vector_320_full_scalar_contraction_k4_k3_v1.json',
    'hook_contraction_k4': BASE / 'hook429_k4_targeted_k3_contraction_v1.json',
    'old_normal': OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json',
    'k3_seal': BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json',
    'heads': BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json',
    'first_lift': BASE / 'hook429_k3_k4_first_symbol_lift_v1.json',
    'first_lower': BASE / 'hook429_k3_k2_first_s_lower_band_repair_v1.json',
    'adjusted': BASE / 'hook429_k4_k5_cokernel_adjusted_lift_v1.json',
}
OUT = BASE / 'hook429_k3_k4_first_s_two_band_repair_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def channel(ch):
    return [G(Fraction(value, c['denominator'])) for c in ch
            for value in c['numerator']]


def active_hook(matrix, report, start):
    row_offset = col_offset = 0
    for block in report['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                matrix[row_offset + row][start + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    return row_offset, col_offset


def main():
    data = {name: json.loads(path.read_text()) for name, path in FILES.items()}
    assert all(row['passed'] for row in data.values())
    normal = data['old_normal']
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    k3_scales = [Fraction(*pair) for pair in
                 data['k3_seal']['hook_primitive_to_unit_highest']]
    k4_scales = {local: Fraction(numerator, denominator)
                 for local, numerator, denominator in data[
                     'hook_contraction_k4']['primitive_to_unit_highest']}
    active2 = [[ZERO for _ in range(29)] for _ in range(16)]
    active3 = [[ZERO for _ in range(43)] for _ in range(24)]
    for row, col, real, imaginary, denominator in data['old_active']['entries']:
        value = G(Fraction(real, denominator),
                  Fraction(imaginary, denominator))
        if 10 <= row < 26 and 7 <= col < 20:
            active2[row - 10][col - 7] = value
        if 26 <= row < 50 and 20 <= col < 39:
            active3[row - 26][col - 20] = value
    assert active_hook(active2, data['hook_k2_active'], 13) == (16, 16)
    assert active_hook(active3, data['hook_k3_active'], 19) == (24, 24)
    wedge2 = [[ZERO for _ in range(29)] for _ in range(24)]
    for col, channels in enumerate(data['old_wedge_k2'][
            'source_column_coordinates_by_radical_type']):
        values = [value / G(old_scales[7 + col]) for value in channel(channels)]
        assert len(values) == 24
        for row, value in enumerate(values):
            wedge2[row][col] = value
    row_offset = 0
    for block in data['hook_wedge_k2']['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                wedge2[row_offset + row][13 + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
    assert row_offset == 24
    matrix = [row + [ZERO] * 43 for row in active2] + [
        wedge + active for wedge, active in zip(wedge2, active3)]
    assert len(matrix) == 40 and all(len(row) == 72 for row in matrix)
    exact_rank = kernel(matrix)[0]
    assert exact_rank == 39 and all(not value for value in matrix[12])
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert rank_mod(matrix, prime, imaginary_unit) == 39
        modular[str(prime)] = 39
    head = data['heads'][
        'old_projection_rank_five_primitive_active_null_sections'][1]
    hook_c3 = {line['hook_k3_local_column']: line['channels']
               for line in data['hook_contraction_k3']['targeted_columns']}
    contraction3 = [ZERO] * 16
    for col, real, imaginary in head['old_coefficients']:
        values = [value / G(old_scales[col]) for value in channel(data[
            'old_contraction_k3']['source_column_coordinates_by_radical_type'][col - 20])]
        factor = G(Fraction(real), Fraction(imaginary))
        contraction3 = [a + factor * b for a, b in zip(contraction3, values)]
    for local, real, imaginary in head['hook_k3_local_coefficients']:
        values = [value / G(k3_scales[local]) for value in channel(hook_c3[local])]
        factor = G(Fraction(real), Fraction(imaginary))
        contraction3 = [a + factor * b for a, b in zip(contraction3, values)]
    assert len(contraction3) == 16 and contraction3[12] == G(11088)
    k1_col3 = [value / G(old_scales[3]) for value in channel(data[
        'old_wedge_k1']['source_column_coordinates_by_radical_type'][1])]
    assert len(k1_col3) == 16 and k1_col3[12] == G(44)
    k1_coefficient = G(-252)
    target2 = [a + k1_coefficient * b for a, b in zip(contraction3, k1_col3)]
    assert not target2[12]
    hook_c4 = {line['hook_k4_local_column']: line['channels']
               for line in data['hook_contraction_k4']['columns']}
    target3 = [ZERO] * 24
    for col, real_num, real_den, imag_num, imag_den in data['adjusted'][
            'adjusted_degree4_correction']:
        factor = G(Fraction(real_num, real_den),
                   Fraction(imag_num, imag_den))
        if col < 25:
            values = [value / G(old_scales[39 + col]) for value in channel(data[
                'old_contraction_k4']['source_column_coordinates_by_radical_type'][col])]
        else:
            local = col - 25
            values = [value / G(k4_scales[local]) for value in channel(hook_c4[local])]
        assert len(values) == 24
        target3 = [a + factor * b for a, b in zip(target3, values)]
    target = target2 + target3
    reduced = [row for index, row in enumerate(matrix) if index != 12]
    rhs = [-value for index, value in enumerate(target) if index != 12]
    correction, pivots = right_solve(reduced, rhs)
    assert all(not (target[row] + sum((matrix[row][col] * correction[col]
                                       for col in range(72)), ZERO))
               for row in range(40))
    report = {
        'schema': 'hook429_k3_k4_first_s_two_band_repair_v2',
        'passed': True,
        'matrix_shape': [40, 72],
        'exact_rank': exact_rank,
        'independent_modular_ranks': modular,
        'sole_missing_row': 12,
        'k1_old_global_column': 3,
        'k1_first_s_coefficient': -252,
        'k2_correction_support': sum(bool(value) for value in correction[:29]),
        'k3_correction_support': sum(bool(value) for value in correction[29:]),
        'correction': [
            [col, value.r.numerator, value.r.denominator,
             value.i.numerator, value.i.denominator]
            for col, value in enumerate(correction) if value],
        'pivot_columns': pivots,
        'complete_degree2_and_degree3_first_s_residual_zero': True,
        'proof': 'The joined first-s correction matrix from degree-two active and wedge source columns plus degree-three active source columns has rank 39 on 40 target rows. Its only missing row is degree-two local row 12, removed by old degree-one column 3 with coefficient -252. The k3 head contraction and the k5-cokernel-adjusted k4 correction contraction are evaluated from independently certified full-tensor blocks. Exact Gaussian-rational elimination produces the displayed source correction, whose residual is zero in all 40 rows. Two Gaussian primes reproduce the rank.',
        'boundary': 'This cancels the s-linear degree-two and degree-three target bands for the displayed partial k3+k4 null-symbol source. The adjusted degree-four correction has zero degree-five active cokernel, but its remaining degree-five target coordinates are not yet checked, and other s-linear bands plus higher s powers remain open. It is not a complete regular identity, physical scalar image, C_sigma source test, gauge descent or irreducibility result.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*FILES.values(), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'rank': exact_rank,
                      'correction_supports': [report['k2_correction_support'],
                                              report['k3_correction_support']]}))


if __name__ == '__main__':
    main()
