#!/usr/bin/env python3
"""Exact full degree-seven symbol lift for the displayed hook-parent head."""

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
HOOK_ACTIVE = BASE / 'hook429_k7_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k6_bands_v1.json'
HOOK_WEDGE = BASE / 'hook429_k6_full_k7_wedge_v1.json'
REPAIR = BASE / 'hook429_k3_k7_targeted_symbol_repair_v1.json'
GATE = BASE / 'hook429_k7_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_k7_full_symbol_lift_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(z):
    return [z.r.numerator, z.r.denominator, z.i.numerator, z.i.denominator]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, HOOK_WEDGE, REPAIR, GATE)
    old_active, hook_active, old_wedge, hook_wedge, repair, gate = [
        json.loads(p.read_text()) for p in paths]
    assert all(d['passed'] for d in (old_active, hook_active, old_wedge,
                                    hook_wedge, repair, gate))
    assert hook_wedge['shape'] == [54, 48]
    matrix = [[ZERO for _ in range(97)] for _ in range(54)]
    for row, col, real, imag, den in old_active['entries']:
        if 166 <= row < 220 and 132 <= col < 173:
            matrix[row - 166][col - 132] = G(Fraction(real, den),
                                             Fraction(imag, den))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[row_offset + row][41 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (54, 56)
    assert kernel(matrix)[0] == gate['exact_rank'] == 52
    old_offsets = hook_wedge['target_offsets']
    assert old_offsets == [0, 8, 22, 32, 38, 46, 50, 52, 54]
    wedge = [[ZERO for _ in range(85)] for _ in range(54)]
    for col in range(37):
        for channel, item in enumerate(old_wedge['wedge_columns_by_target_type'][col]):
            for row, numerator in enumerate(item['numerator']):
                wedge[old_offsets[channel] + row][col] = G(Fraction(
                    numerator, item['denominator']))
    for col in range(48):
        for channel, weight in enumerate(hook_wedge['target_weights']):
            item = hook_wedge['columns'][str(col)][str(tuple(weight))]
            for row, numerator in enumerate(item['numerator']):
                wedge[old_offsets[channel] + row][37 + col] = G(Fraction(
                    numerator, item['denominator']))
    previous = [ZERO] * 85
    for col, rn, rd, inn, ind in repair['adjusted_degree6_correction']:
        previous[col] = G(Fraction(rn, rd), Fraction(inn, ind))
    residual = [sum((row[col] * previous[col] for col in range(85)), ZERO)
                for row in wedge]
    assert not (residual[14] * G(21) + residual[15] * G(11))
    assert not residual[34]
    kept = [row for row in range(54) if row not in (15, 34)]
    reduced = [matrix[row] for row in kept]
    assert kernel(reduced)[0] == 52
    correction, pivots = right_solve(reduced, [-residual[row] for row in kept])
    final = [residual[row] + sum((matrix[row][col] * correction[col]
             for col in range(97)), ZERO) for row in range(54)]
    assert not any(final)
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 52, '65537': 52}
    report = {
        'schema': 'hook429_k3_k7_full_symbol_lift_v1', 'passed': True,
        'degree7_active_shape': [54, 97], 'degree7_active_rank': 52,
        'independent_modular_ranks': modular,
        'degree7_wedge_support': sum(bool(x) for x in residual),
        'degree7_wedge_cokernel_duals': gate['left_cokernel_duals'],
        'degree7_wedge_cokernel_zero': True,
        'degree7_old_correction_support': sum(bool(x) for x in correction[:41]),
        'degree7_hook_correction_support': sum(bool(x) for x in correction[41:]),
        'degree7_correction': [[col, *encode(x)]
                               for col, x in enumerate(correction) if x],
        'degree7_pivot_columns': pivots,
        'complete_degree7_target_residual_zero': True,
        'proof': 'The full 54-row degree-seven wedge of the degree-six source is assembled from archived old and independently full-tensor-checked hook columns. Its two active-cokernel dual pairings vanish exactly. The joined degree-seven active matrix has rank 52 over Gaussian rationals and two Gaussian primes; 52 selected rows are independent. Exact elimination gives the displayed degree-seven source correction and all 54 residual rows vanish.',
        'boundary': 'A null-symbol lift through degree seven for one fixed degree-three head, not a complete polynomial identity. The degree-seven source can wedge into degree eight; s-linear higher bands, componentwise C_sigma source membership, gauge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'wedge_support': report[
                      'degree7_wedge_support'], 'correction_supports': [
                      report['degree7_old_correction_support'],
                      report['degree7_hook_correction_support']]}))


if __name__ == '__main__':
    main()
