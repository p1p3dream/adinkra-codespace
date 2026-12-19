#!/usr/bin/env python3
"""Adjust k6 active-null freedom to cancel both k7 cokernel duals."""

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
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k6_bands_v1.json'
HOOK_WEDGE = BASE / 'hook429_k6_targeted_k7_wedge_v1.json'
FULL_WEDGE = BASE / 'hook429_k6_full_k7_wedge_v1.json'
PRIOR = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'
GATE = BASE / 'hook429_k7_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_k7_targeted_symbol_repair_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(z):
    return [z.r.numerator, z.r.denominator, z.i.numerator, z.i.denominator]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, HOOK_WEDGE, FULL_WEDGE, PRIOR, GATE)
    old_active, hook_active, old_wedge, hook_wedge, full_wedge, prior, gate = [
        json.loads(p.read_text()) for p in paths]
    assert all(d['passed'] for d in (old_active, hook_active, old_wedge,
                                    hook_wedge, full_wedge, prior, gate))
    assert gate['necessary_degree7_wedge_duals'] == [
        [[14, 21, 0], [15, 11, 0]], [[34, 1, 0]]]
    active = [[ZERO for _ in range(85)] for _ in range(46)]
    for row, col, real, imag, den in old_active['entries']:
        if 120 <= row < 166 and 95 <= col < 132:
            active[row - 120][col - 95] = G(Fraction(real, den),
                                             Fraction(imag, den))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                active[row_offset + row][37 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (46, 48)
    assert kernel(active)[0] == 44
    wedge = [[ZERO for _ in range(85)] for _ in range(2)]
    for col in range(37):
        for i, (channel, dual) in enumerate(((1, ((6, 21), (7, 11))),
                                            (3, ((2, 1),)))):
            x = old_wedge['wedge_columns_by_target_type'][col][channel]
            wedge[i][col] = G(Fraction(sum(c * x['numerator'][r] for r, c in dual),
                                       x['denominator']))
    for col in range(48):
        for i, (weight, dual) in enumerate((((3, 1, 1, 1), ((6, 21), (7, 11))),
                                            ((3, 3, 3, 1), ((2, 1),)))):
            x = full_wedge['columns'][str(col)][str(weight)]
            wedge[i][37 + col] = G(Fraction(
                sum(c * x['numerator'][r] for r, c in dual), x['denominator']))
    correction = [ZERO] * 85
    for col, rn, rd, inn, ind in prior['degree6_correction']:
        correction[col] = G(Fraction(rn, rd), Fraction(inn, ind))
    residual = [sum((row[col] * correction[col] for col in range(85)), ZERO)
                for row in wedge]
    assert [encode(x) for x in residual] == hook_wedge[
        'fixed_correction_total_residual']
    rank, pivots, active_null = kernel(active)
    assert (rank, len(active_null)) == (44, 41)
    response = [[sum((row[col] * null[col] for col in range(85)), ZERO)
                 for null in active_null] for row in wedge]
    assert kernel(response)[0] == 2
    multiplier, response_pivots = right_solve(response, [-z for z in residual])
    adjusted = [correction[col] + sum((multiplier[j] * active_null[j][col]
                for j in range(len(active_null))), ZERO) for col in range(85)]
    assert all(sum((row[col] * adjusted[col] for col in range(85)), ZERO) ==
               sum((row[col] * correction[col] for col in range(85)), ZERO)
               for row in active)
    assert all(not sum((row[col] * adjusted[col] for col in range(85)), ZERO)
               for row in wedge)
    modular = {str(prime): {'active': rank_mod(active, prime, unit),
                            'active_plus_wedge': rank_mod(active + wedge, prime, unit)}
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': {'active': 44, 'active_plus_wedge': 46},
                       '65537': {'active': 44, 'active_plus_wedge': 46}}
    report = {
        'schema': 'hook429_k3_k7_targeted_symbol_repair_v1', 'passed': True,
        'degree6_active_shape': [46, 85], 'degree6_active_rank': 44,
        'degree6_active_nullity': len(active_null),
        'degree7_targeted_duals': gate['left_cokernel_duals'],
        'fixed_degree7_residual': [encode(x) for x in residual],
        'nullspace_wedge_response_rank': 2,
        'active_plus_wedge_rank': 46,
        'independent_modular_ranks': modular,
        'response_pivots': response_pivots,
        'response_multipliers': [[j, *encode(x)] for j, x in
                                 enumerate(multiplier) if x],
        'adjusted_degree6_correction': [[col, *encode(x)]
                                       for col, x in enumerate(adjusted) if x],
        'adjusted_degree6_correction_support': sum(bool(x) for x in adjusted),
        'complete_degree6_residual_unchanged_zero': True,
        'degree7_active_cokernel_residual_zero': True,
        'proof': 'The degree-six active matrix has rank 44 and a 41-dimensional kernel. The two degree-seven active-cokernel duals have a rank-two response on that kernel, so the particular degree-six correction can be adjusted to make both pairings zero without changing any of the 46 degree-six equations. Exact Gaussian-rational elimination gives the displayed adjusted correction; two Gaussian-prime ranks independently confirm the active-plus-wedge rank increment.',
        'boundary': 'The two necessary degree-seven cokernel pairings vanish after a degree-six active-null adjustment. The remaining 52 degree-seven target equations and an explicit degree-seven source correction remain to be checked.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'response_rank': 2,
                      'adjusted_support': report['adjusted_degree6_correction_support']}))


if __name__ == '__main__':
    main()
