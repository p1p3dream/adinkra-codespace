#!/usr/bin/env python3
"""Exact degree-five symbol correction after the k4 cokernel adjustment."""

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
HOOK_ACTIVE = BASE / 'hook429_k5_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_full_scalar_wedge_k4_k5_v1.json'
HOOK_WEDGE = BASE / 'hook429_k4_targeted_k5_full_wedge_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
ADJUSTED = BASE / 'hook429_k4_k5_cokernel_adjusted_lift_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(z):
    return [z.r.numerator, z.r.denominator, z.i.numerator, z.i.denominator]


def channel(channels):
    return [G(Fraction(value, item['denominator']))
            for item in channels for value in item['numerator']]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, HOOK_WEDGE,
             OLD_NORMAL, ADJUSTED, INDEX)
    old_active, hook_active, old_wedge, hook_wedge, normal, adjusted, index = [
        json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in
               (old_active, hook_active, old_wedge, hook_wedge,
                normal, adjusted, index))
    assert len(index['target_line_ids'][82:120]) == 38
    assert len(index['source_line_ids'][64:95]) == 31
    matrix = [[ZERO for _ in range(71)] for _ in range(38)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 82 <= row < 120 and 64 <= col < 95:
            matrix[row - 82][col - 64] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                matrix[row_offset + row][31 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (36, 40)
    rank = kernel(matrix)[0]
    assert rank == 37
    assert all(not (matrix[6][col] * G(21) + matrix[7][col] * G(11))
               for col in range(71))
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    hook_scales = {local: Fraction(a, b) for local, a, b in
                   hook_wedge['primitive_to_unit_highest']}
    hook_columns = {line['hook_k4_local_column']: line['channels']
                    for line in hook_wedge['columns']}
    residual = [ZERO] * 38
    for col, rn, rd, inn, ind in adjusted['adjusted_degree4_correction']:
        coefficient = G(Fraction(rn, rd), Fraction(inn, ind))
        if col < 25:
            values = [value / G(old_scales[39 + col]) for value in channel(
                old_wedge['source_column_coordinates_by_radical_type'][col])]
        else:
            local = col - 25
            values = [value / G(hook_scales[local]) for value in channel(
                hook_columns[local])]
        assert len(values) == 38
        residual = [a + coefficient * b for a, b in zip(residual, values)]
    assert any(residual)
    assert not (residual[6] * G(21) + residual[7] * G(11))
    reduced = [row for index, row in enumerate(matrix) if index != 7]
    target = [-value for index, value in enumerate(residual) if index != 7]
    correction, pivots = right_solve(reduced, target)
    assert all(not (residual[row] + sum((matrix[row][col] * correction[col]
                                       for col in range(71)), ZERO))
               for row in range(38))
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert rank_mod(matrix, prime, imaginary_unit) == 37
        assert rank_mod(reduced, prime, imaginary_unit) == 37
        modular[str(prime)] = 37
    report = {
        'schema': 'hook429_k3_k5_second_symbol_lift_v1',
        'passed': True,
        'degree5_active_matrix_shape': [38, 71],
        'degree5_active_exact_rank': rank,
        'independent_modular_ranks': modular,
        'degree5_active_cokernel': [[6, 21], [7, 11]],
        'degree5_wedge_support': sum(bool(value) for value in residual),
        'degree5_wedge_cokernel_zero': True,
        'degree5_old_correction_support': sum(bool(value) for value in correction[:31]),
        'degree5_hook_correction_support': sum(bool(value) for value in correction[31:]),
        'degree5_correction': [
            [col, *encode(value)] for col, value in enumerate(correction)
            if value],
        'degree5_pivot_columns': pivots,
        'complete_degree5_target_residual_zero': True,
        'proof': 'The full 38-row degree-five wedge of the adjusted degree-four source is assembled from the archived old and six independently full-tensor-checked hook columns after exact unit-highest normalization. It has zero pairing with the unique degree-five active cokernel. The degree-five old-plus-hook active matrix has exact rank 37 on 38 rows, reproduced at two Gaussian primes. Exact Gaussian-rational elimination supplies the displayed degree-five source correction, which cancels all 38 target rows, including the omitted dependent row.',
        'boundary': 'This is a second null-symbol lift through target degree five for one parity-eligible mixed k3 head, not a complete null-symbol solution. The degree-five source wedges into target degree six. Its s-linear contraction and the remaining s-linear bands, physical scalar image, C_sigma source membership, gauge descent and irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'wedge_support': report['degree5_wedge_support'],
                      'correction_supports': [report[
                          'degree5_old_correction_support'], report[
                          'degree5_hook_correction_support']]}))


if __name__ == '__main__':
    main()
