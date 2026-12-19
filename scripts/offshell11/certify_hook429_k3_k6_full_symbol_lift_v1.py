#!/usr/bin/env python3
"""Exact full degree-six symbol lift for the displayed hook-parent head."""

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
HOOK_ACTIVE = BASE / 'hook429_k6_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k5_bands_v1.json'
HOOK_WEDGE = BASE / 'hook429_k5_full_k6_wedge_v1.json'
REPAIR = BASE / 'hook429_k3_k6_targeted_symbol_repair_v1.json'
GATE = BASE / 'hook429_k6_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'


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
    assert hook_wedge['shape'] == [46, 40]
    matrix = [[ZERO for _ in range(85)] for _ in range(46)]
    for row, col, real, imag, den in old_active['entries']:
        if 120 <= row < 166 and 95 <= col < 132:
            matrix[row - 120][col - 95] = G(Fraction(real, den),
                                             Fraction(imag, den))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[row_offset + row][37 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (46, 48)
    assert kernel(matrix)[0] == gate['exact_rank'] == 44
    old_offsets = hook_wedge['target_offsets']
    assert old_offsets == [0, 8, 16, 24, 32, 40, 42, 44, 46]
    wedge = [[ZERO for _ in range(71)] for _ in range(46)]
    for col in range(31):
        for channel, item in enumerate(old_wedge['wedge_columns_by_target_type'][col]):
            for row, numerator in enumerate(item['numerator']):
                wedge[old_offsets[channel] + row][col] = G(Fraction(
                    numerator, item['denominator']))
    for col in range(40):
        for channel, weight in enumerate(hook_wedge['target_weights']):
            item = hook_wedge['columns'][str(col)][str(tuple(weight))]
            for row, numerator in enumerate(item['numerator']):
                wedge[old_offsets[channel] + row][31 + col] = G(Fraction(
                    numerator, item['denominator']))
    previous = [ZERO] * 71
    for col, rn, rd, inn, ind in repair['adjusted_degree5_correction']:
        previous[col] = G(Fraction(rn, rd), Fraction(inn, ind))
    residual = [sum((row[col] * previous[col] for col in range(71)), ZERO)
                for row in wedge]
    assert all(not residual[row] for row in gate['necessary_degree6_wedge_rows'])
    kept = [row for row in range(46) if row not in (12, 36)]
    reduced = [matrix[row] for row in kept]
    assert kernel(reduced)[0] == 44
    correction, pivots = right_solve(reduced, [-residual[row] for row in kept])
    final = [residual[row] + sum((matrix[row][col] * correction[col]
             for col in range(85)), ZERO) for row in range(46)]
    assert not any(final)
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 44, '65537': 44}
    report = {
        'schema': 'hook429_k3_k6_full_symbol_lift_v1', 'passed': True,
        'degree6_active_shape': [46, 85], 'degree6_active_rank': 44,
        'independent_modular_ranks': modular,
        'degree6_wedge_support': sum(bool(x) for x in residual),
        'degree6_wedge_cokernel_rows': [12, 36],
        'degree6_wedge_cokernel_zero': True,
        'degree6_old_correction_support': sum(bool(x) for x in correction[:37]),
        'degree6_hook_correction_support': sum(bool(x) for x in correction[37:]),
        'degree6_correction': [[col, *encode(x)]
                               for col, x in enumerate(correction) if x],
        'degree6_pivot_columns': pivots,
        'complete_degree6_target_residual_zero': True,
        'proof': 'The full 46-row degree-six wedge of the adjusted degree-five source is assembled from archived old and independently full-tensor-checked hook columns. Its two active-cokernel rows vanish exactly. The joined degree-six active matrix has rank 44 over Gaussian rationals and two Gaussian primes; its other 44 rows are independent. Exact elimination gives the displayed degree-six source correction and all 46 residual rows vanish.',
        'boundary': 'A null-symbol lift through degree six for one fixed degree-three head, not a complete polynomial identity. The degree-six source can wedge into degree seven; s-linear higher bands, componentwise C_sigma source membership, gauge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'wedge_support': report[
                      'degree6_wedge_support'], 'correction_supports': [
                      report['degree6_old_correction_support'],
                      report['degree6_hook_correction_support']]}))


if __name__ == '__main__':
    main()
