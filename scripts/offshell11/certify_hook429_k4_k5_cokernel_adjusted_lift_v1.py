#!/usr/bin/env python3
"""Adjust the mixed k3 head's k4 correction to kill the k5 active cokernel."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k4_active_factor_v1.json'
HOOK_K5_ACTIVE = BASE / 'hook429_k5_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_full_scalar_wedge_k4_k5_v1.json'
HOOK_WEDGE = BASE / 'hook429_k4_targeted_k5_first_wedge_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
FIRST_LIFT = BASE / 'hook429_k3_k4_first_symbol_lift_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'hook429_k4_k5_cokernel_adjusted_lift_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(z):
    return [z.r.numerator, z.r.denominator, z.i.numerator, z.i.denominator]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, HOOK_K5_ACTIVE, OLD_WEDGE, HOOK_WEDGE,
             OLD_NORMAL, FIRST_LIFT, INDEX)
    old_active, hook_active, hook_k5_active, old_wedge, hook_wedge, normal, first, index = [
        json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in
               (old_active, hook_active, hook_k5_active, old_wedge, hook_wedge,
                normal, first, index))
    assert len(index['target_line_ids'][82:120]) == 38
    k5_active = [[ZERO for _ in range(71)] for _ in range(38)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 82 <= row < 120 and 64 <= col < 95:
            k5_active[row - 82][col - 64] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    k5_row_offset = k5_col_offset = 0
    for block in hook_k5_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                k5_active[k5_row_offset + row][31 + k5_col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        k5_row_offset += block['target_rows']
        k5_col_offset += block['source_columns']
    assert (k5_row_offset, k5_col_offset) == (36, 40)
    k5_rank, _, k5_left_basis = kernel(
        [list(column) for column in zip(*k5_active)])
    assert k5_rank == 37 and len(k5_left_basis) == 1
    assert k5_left_basis[0] == [ZERO] * 6 + [G(Fraction(21, 11)), G(1)] + [ZERO] * 30
    assert all(not (k5_active[6][col] * G(21) +
                    k5_active[7][col] * G(11)) for col in range(71))
    locals_ = [5, 10, 12, 22, 24, 28]
    matrix = [[ZERO for _ in range(31)] for _ in range(32)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 50 <= row < 82 and 39 <= col < 64:
            matrix[row - 50][col - 39] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                local = col_offset + col
                if local in locals_:
                    matrix[row_offset + row][25 + locals_.index(local)] = G(
                        Fraction(real, block['coefficient_denominator']),
                        Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (32, 32)
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    hook_scales = {local: Fraction(a, b) for local, a, b in
                   hook_wedge['primitive_to_unit_highest']}
    hook_columns = {row['hook_k4_local_column']: row
                    for row in hook_wedge['columns']}
    scalar = []
    for col, channels in enumerate(old_wedge[
            'source_column_coordinates_by_radical_type']):
        first_channel = channels[0]
        values = [G(Fraction(value, first_channel['denominator']) /
                    old_scales[39 + col])
                  for value in first_channel['numerator']]
        assert len(values) == 14
        scalar.append(values[6] * G(21) + values[7] * G(11))
    for local in locals_:
        line = hook_columns[local]
        values = [G(Fraction(value, line['denominator']) /
                    hook_scales[local]) for value in line['numerator']]
        assert len(values) == 14
        scalar.append(values[6] * G(21) + values[7] * G(11))
    assert len(scalar) == 31
    rank, _, null_basis = kernel(matrix)
    augmented_rank = kernel(matrix + [scalar])[0]
    assert (rank, augmented_rank, len(null_basis)) == (24, 25, 7)
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        ranks = [rank_mod(matrix, prime, imaginary_unit),
                 rank_mod(matrix + [scalar], prime, imaginary_unit)]
        assert ranks == [24, 25]
        modular[str(prime)] = ranks
    original = [ZERO] * 31
    for col, rn, rd, inn, ind in first['explicit_degree4_correction']:
        local = col if col < 25 else 25 + locals_.index(col - 25)
        original[local] = G(Fraction(rn, rd), Fraction(inn, ind))

    def pair(vector):
        return sum((a * b for a, b in zip(scalar, vector)), ZERO)

    old_value = pair(original)
    assert old_value == G(0, Fraction(-22586949, 160))
    chosen = next((index, vector, pair(vector))
                  for index, vector in enumerate(null_basis) if pair(vector))
    null_index, null_vector, null_value = chosen
    assert null_index == 4 and null_value == G(1029105)
    assert all(not sum((value * null_vector[col]
                        for col, value in enumerate(row)), ZERO)
               for row in matrix)
    multiplier = -old_value / null_value
    adjusted = [a + multiplier * b for a, b in zip(original, null_vector)]
    assert not pair(adjusted)
    assert all(not sum((matrix[row][col] * (adjusted[col] - original[col])
                        for col in range(31)), ZERO)
               for row in range(32))
    def full_col(col):
        return col if col < 25 else 25 + locals_[col - 25]
    report = {
        'schema': 'hook429_k4_k5_cokernel_adjusted_lift_v1',
        'passed': True,
        'restricted_degree4_active_shape': [32, 31],
        'degree5_active_shape': [38, 71],
        'degree5_active_rank': k5_rank,
        'restricted_degree4_active_rank': rank,
        'active_plus_k5_cokernel_rank': augmented_rank,
        'independent_modular_ranks': modular,
        'k5_active_cokernel_functional_first_block': [[6, 21], [7, 11]],
        'original_k5_cokernel': encode(old_value),
        'nullspace_basis_index': null_index,
        'nullspace_cokernel': encode(null_value),
        'nullspace_multiplier': encode(multiplier),
        'adjusted_k5_cokernel_zero': True,
        'degree4_active_residual_unchanged': True,
        'adjusted_degree4_correction_support': sum(bool(z) for z in adjusted),
        'adjusted_degree4_correction': [
            [full_col(col), *encode(z)] for col, z in enumerate(adjusted) if z],
        'proof': 'The old-plus-six-targeted-hook degree-four active matrix has rank 24, but adjoining the exact degree-five active cokernel functional raises its rank to 25. Its nullspace therefore contains a direction that changes the degree-five cokernel without changing the degree-four active image. The displayed null vector and Gaussian-rational multiplier cancel the nonzero cokernel of the first correction exactly. Two Gaussian primes reproduce both ranks. All targeted hook wedge columns were separately checked against their complete first-channel physical tensors.',
        'boundary': 'The adjusted k4 correction still cancels the k3 head wedge in degree four and now has zero degree-five active cokernel. The remaining 37 degree-five target coordinates, higher-degree corrections, s-linear bands, full regular identity, scalar image, C_sigma membership and gauge remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'adjusted_support': report[
                          'adjusted_degree4_correction_support']}))


if __name__ == '__main__':
    main()
