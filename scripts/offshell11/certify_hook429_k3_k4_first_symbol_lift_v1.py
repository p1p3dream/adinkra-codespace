#!/usr/bin/env python3
"""Exact first degree-four correction of a parity-eligible mixed k3 head."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, ONE, kernel
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k4_active_factor_v1.json'
HOOK_K3_ACTIVE = BASE / 'hook429_k3_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_full_scalar_wedge_k3_k4_v1.json'
HOOK_WEDGE = BASE / 'hook429_k3_full_k4_wedge_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
K3_SEAL = BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'hook429_k3_k4_first_symbol_lift_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def right_solve(matrix, target):
    work = [row.copy() + [value] for row, value in zip(matrix, target)]
    rank = 0
    pivots = []
    for col in range(len(matrix[0])):
        pivot = next((i for i in range(rank, len(work)) if work[i][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        factor = work[rank][col]
        work[rank] = [value / factor for value in work[rank]]
        for i in range(len(work)):
            if i != rank and work[i][col]:
                factor = work[i][col]
                work[i] = [a - factor * b for a, b in
                           zip(work[i], work[rank])]
        pivots.append(col)
        rank += 1
        if rank == len(work):
            break
    assert rank == len(work)
    solution = [ZERO] * len(matrix[0])
    for i, col in enumerate(pivots):
        solution[col] = work[i][-1]
    assert all(sum((a * b for a, b in zip(row, solution)), ZERO) == value
               for row, value in zip(matrix, target))
    return solution, pivots


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, HOOK_K3_ACTIVE, OLD_WEDGE, HOOK_WEDGE,
             OLD_NORMAL, K3_SEAL, HEADS, INDEX)
    data = [json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in data)
    old_active, hook_active, hook_k3_active, old_wedge, hook_wedge, old_normal, \
        k3_seal, heads, index = data
    assert k3_seal['exact_ranks'] == {
        'active': 23, 'wedge': 30, 'stacked': 43}
    assert len(index['source_line_ids'][39:64]) == 25
    assert len(index['target_line_ids'][50:82]) == 32
    degree4 = [[ZERO for _ in range(57)] for _ in range(32)]
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 50 <= row < 82 and 39 <= col < 64:
            degree4[row - 50][col - 39] = G(
                Fraction(real, denominator), Fraction(imaginary, denominator))
    offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                degree4[offset + row][25 + offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        offset += block['source_columns']
    assert offset == 32
    exact_rank = kernel(degree4)[0]
    assert exact_rank == 32
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert imaginary_unit * imaginary_unit % prime == prime - 1
        assert rank_mod(degree4, prime, imaginary_unit) == 32
        modular[str(prime)] = 32
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in old_normal['primitive_source_scales_k0_k4']}
    hook_scales = [Fraction(*pair)
                   for pair in k3_seal['hook_primitive_to_unit_highest']]
    old_columns = old_wedge['source_column_coordinates_by_radical_type']
    hook_columns = {row['hook_k3_local_column']: row['channels']
                    for row in hook_wedge['columns']}

    def wedge_column(channels, scale):
        result = []
        for channel in channels:
            result.extend(G(Fraction(value, channel['denominator']) / scale)
                          for value in channel['numerator'])
        assert len(result) == 32
        return result

    candidate = heads['old_projection_rank_five_primitive_active_null_sections'][1]
    assert candidate['old_coefficients'] and candidate[
        'hook_k3_local_coefficients']
    active_residual = [ZERO] * 24
    old_head = {col: G(Fraction(real), Fraction(imaginary))
                for col, real, imaginary in candidate['old_coefficients']}
    hook_head = {col: G(Fraction(real), Fraction(imaginary))
                 for col, real, imaginary in candidate[
                     'hook_k3_local_coefficients']}
    for row, col, real, imaginary, denominator in old_active['entries']:
        if 26 <= row < 50 and col in old_head:
            active_residual[row - 26] += G(
                Fraction(real, denominator),
                Fraction(imaginary, denominator)) * old_head[col]
    offset = 0
    for block in hook_k3_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                if offset + col in hook_head:
                    active_residual[offset + row] += G(
                        Fraction(real, block['coefficient_denominator']),
                        Fraction(imaginary, block['coefficient_denominator'])) * (
                            hook_head[offset + col])
        offset += block['source_columns']
    assert offset == 24 and not any(active_residual)
    residual = [ZERO] * 32
    for col, real, imaginary in candidate['old_coefficients']:
        assert imaginary == 0
        vector = wedge_column(old_columns[col - 20], old_scales[col])
        residual = [a + G(Fraction(real)) * b
                    for a, b in zip(residual, vector)]
    for local, real, imaginary in candidate['hook_k3_local_coefficients']:
        assert imaginary == 0
        vector = wedge_column(hook_columns[local], hook_scales[local])
        residual = [a + G(Fraction(real)) * b
                    for a, b in zip(residual, vector)]
    assert any(residual)
    correction, pivots = right_solve(degree4, [-value for value in residual])
    report = {
        'schema': 'hook429_k3_k4_first_symbol_lift_v1',
        'passed': True,
        'degree4_active_matrix_shape': [32, 57],
        'degree4_active_exact_rank': exact_rank,
        'degree4_active_modular_ranks': modular,
        'every_degree3_active_null_head_has_degree4_symbol_correction': True,
        'explicit_mixed_head_index': 1,
        'explicit_mixed_head_old_coefficients': candidate['old_coefficients'],
        'explicit_mixed_head_hook_k3_coefficients': candidate[
            'hook_k3_local_coefficients'],
        'explicit_head_wedge_support': sum(bool(value) for value in residual),
        'explicit_degree3_active_residual_zero': True,
        'explicit_degree4_correction_support': sum(bool(value) for value in correction),
        'degree4_pivot_columns': pivots,
        'explicit_degree4_correction': [
            [col, value.r.numerator, value.r.denominator,
             value.i.numerator, value.i.denominator]
            for col, value in enumerate(correction) if value],
        'exact_degree4_residual_zero': True,
        'proof': 'The complete 32-by-57 degree-four old-plus-hook active diagonal has exact rank 32, reproduced at two Gaussian primes. Hence it is onto and can cancel the degree-four wedge of every degree-three active-null source. The displayed mixed parity-eligible head is evaluated with the archived old and newly sealed hook wedge coefficients after their exact primitive-to-unit-highest scales; sparse Gaussian-rational elimination gives an explicit correction with zero residual in all 32 scalar target rows.',
        'boundary': 'First null-symbol lift through target radical degree four only. The correction wedges into degree five, and s-linear contraction couples adjacent grades on the regular near-null chart. Neither full regular lift, actual Fhat scalar overlap, old C_sigma source membership, gauge descent nor irreducibility follows.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'rank': exact_rank,
                      'wedge_support': report['explicit_head_wedge_support'],
                      'correction_support': report[
                          'explicit_degree4_correction_support']}))


if __name__ == '__main__':
    main()
