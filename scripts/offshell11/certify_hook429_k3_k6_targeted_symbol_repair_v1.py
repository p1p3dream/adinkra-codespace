#!/usr/bin/env python3
"""Adjust k5 active-null freedom to cancel both k6 cokernel rows."""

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
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k5_bands_v1.json'
HOOK_WEDGE = BASE / 'hook429_k5_targeted_k6_wedge_v1.json'
PRIOR = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'
GATE = BASE / 'hook429_k6_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_k6_targeted_symbol_repair_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def encode(z):
    return [z.r.numerator, z.r.denominator, z.i.numerator, z.i.denominator]


def main():
    paths = (OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, HOOK_WEDGE, PRIOR, GATE)
    old_active, hook_active, old_wedge, hook_wedge, prior, gate = [
        json.loads(p.read_text()) for p in paths]
    assert all(d['passed'] for d in (old_active, hook_active, old_wedge,
                                    hook_wedge, prior, gate))
    assert gate['necessary_degree6_wedge_rows'] == [12, 36]
    active = [[ZERO for _ in range(71)] for _ in range(38)]
    for row, col, real, imag, den in old_active['entries']:
        if 82 <= row < 120 and 64 <= col < 95:
            active[row - 82][col - 64] = G(Fraction(real, den),
                                           Fraction(imag, den))
    row_offset = col_offset = 0
    for block in hook_active['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                active[row_offset + row][31 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (36, 40)
    assert kernel(active)[0] == 37
    wedge = [[ZERO for _ in range(71)] for _ in range(2)]
    for col in range(31):
        for i, (channel, row) in enumerate(((1, 4), (4, 4))):
            x = old_wedge['wedge_columns_by_target_type'][col][channel]
            wedge[i][col] = G(Fraction(x['numerator'][row], x['denominator']))
    for col in range(40):
        for i, weight in enumerate(('(2, 2, 2, 0)', '(4, 2, 2, 2)')):
            num, den = hook_wedge['hook_wedge_rows'][str(col)][weight]
            wedge[i][31 + col] = G(Fraction(num, den))
    correction = [ZERO] * 71
    for col, rn, rd, inn, ind in prior['degree5_correction']:
        correction[col] = G(Fraction(rn, rd), Fraction(inn, ind))
    residual = [sum((row[col] * correction[col] for col in range(71)), ZERO)
                for row in wedge]
    assert [encode(z) for z in residual] == hook_wedge[
        'fixed_correction_total_residual'][:0] + [
            [x[0], x[1], 0, 1] for x in hook_wedge['fixed_correction_total_residual']]
    rank, pivots, active_null = kernel(active)
    assert (rank, len(active_null)) == (37, 34)
    response = [[sum((row[col] * null[col] for col in range(71)), ZERO)
                 for null in active_null] for row in wedge]
    assert kernel(response)[0] == 2
    multiplier, response_pivots = right_solve(response, [-z for z in residual])
    adjusted = [correction[col] + sum((multiplier[j] * active_null[j][col]
                for j in range(len(active_null))), ZERO) for col in range(71)]
    assert all(sum((row[col] * adjusted[col] for col in range(71)), ZERO) ==
               sum((row[col] * correction[col] for col in range(71)), ZERO)
               for row in active)
    assert all(not sum((row[col] * adjusted[col] for col in range(71)), ZERO)
               for row in wedge)
    modular = {str(prime): {'active': rank_mod(active, prime, unit),
                            'active_plus_wedge': rank_mod(active + wedge, prime, unit)}
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': {'active': 37, 'active_plus_wedge': 39},
                       '65537': {'active': 37, 'active_plus_wedge': 39}}
    report = {
        'schema': 'hook429_k3_k6_targeted_symbol_repair_v1', 'passed': True,
        'degree5_active_shape': [38, 71], 'degree5_active_rank': 37,
        'degree5_active_nullity': len(active_null),
        'degree6_targeted_rows': [12, 36],
        'fixed_degree6_residual': [encode(x) for x in residual],
        'nullspace_wedge_response_rank': 2,
        'active_plus_wedge_rank': 39,
        'independent_modular_ranks': modular,
        'response_pivots': response_pivots,
        'response_multipliers': [[j, *encode(x)] for j, x in
                                 enumerate(multiplier) if x],
        'adjusted_degree5_correction': [[col, *encode(x)]
                                       for col, x in enumerate(adjusted) if x],
        'adjusted_degree5_correction_support': sum(bool(x) for x in adjusted),
        'complete_degree5_residual_unchanged_zero': True,
        'degree6_active_cokernel_residual_zero': True,
        'proof': 'The degree-five active matrix has rank 37 and a 34-dimensional kernel. The two degree-six active cokernel rows have a rank-two response on that kernel, so the particular degree-five correction can be adjusted to make both rows zero without changing any of the 38 degree-five equations. Exact Gaussian-rational elimination gives the displayed adjusted correction; two Gaussian-prime ranks independently confirm the active-plus-wedge rank increment.',
        'boundary': 'The two necessary degree-six cokernel rows vanish after a degree-five active-null adjustment. The remaining 44 degree-six target rows and an explicit degree-six source correction have not been computed. Later symbol and s-linear bands, source membership, gauge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'response_rank': 2,
                      'adjusted_support': report['adjusted_degree5_correction_support']}))


if __name__ == '__main__':
    main()
