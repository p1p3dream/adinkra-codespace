#!/usr/bin/env python3
"""Exact two-row active cokernel at the seventh radical degree."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel, primitive
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k7_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k6_bands_v1.json'
CORRECTION = BASE / 'hook429_k3_k6_full_symbol_lift_v1.json'
OUT = BASE / 'hook429_k7_active_cokernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (INDEX, OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, CORRECTION)
    index, old, hook, wedge, correction = [json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (index, old, hook, wedge, correction))
    source = index['by_radical_degree'][7]
    assert source['target_row_start'] == 166 and source['target_rows'] == 54
    assert source['source_column_start'] == 132 and source['source_columns'] == 41
    assert wedge['wedge_shape'] == [54, 37]
    matrix = [[ZERO for _ in range(97)] for _ in range(54)]
    for row, col, real, imag, den in old['entries']:
        if 166 <= row < 220 and 132 <= col < 173:
            matrix[row - 166][col - 132] = G(Fraction(real, den), Fraction(imag, den))
    row_offset = col_offset = 0
    block_ranks = []
    for block in hook['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[row_offset + row][41 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        block_ranks.append([block['weight_doubled'], block['target_rows'],
                            kernel(matrix[row_offset:row_offset + block['target_rows']])[0]])
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (54, 56)
    exact_rank = kernel(matrix)[0]
    assert exact_rank == 52
    transpose = [[matrix[row][col] for row in range(54)] for col in range(97)]
    left = kernel(transpose)[2]
    duals = []
    for vector in left:
        _, raw = primitive(vector)
        duals.append([[row, real, imag] for row, (real, imag) in enumerate(raw)
                      if real or imag])
    assert duals == [[[14, 21, 0], [15, 11, 0]], [[34, 1, 0]]]
    assert all(not (matrix[14][col] * G(21) + matrix[15][col] * G(11)) for col in range(97))
    assert not any(matrix[34])
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 52, '65537': 52}
    report = {
        'schema': 'hook429_k7_active_cokernel_v1', 'passed': True,
        'matrix_shape': [54, 97], 'old_source_columns': 41,
        'hook_source_columns': 56, 'exact_rank': 52,
        'modular_ranks': modular, 'left_cokernel_duals': duals,
        'block_ranks': block_ranks,
        'necessary_degree7_wedge_duals': duals,
        'degree6_old_wedge_available': True,
        'degree6_hook_wedge_available': False,
        'proof': 'The complete old and hook degree-seven active-factor matrices join to rank 52 on 54 target rows over Gaussian rationals and two independent Gaussian primes. One exact cokernel functional is 21 times local row 14 plus 11 times local row 15 in weight [3,1,1,1]; the other is local row 34 in weight [3,3,3,1]. A degree-six wedge can be canceled by a degree-seven active correction only if both dual pairings vanish. The old degree-six wedge is archived; the hook degree-six wedge is the missing computation.',
        'boundary': 'A necessary two-dual degree-seven gate, not the wedge residual or a degree-seven lift decision. The fixed degree-six correction is one particular solution and may be adjusted within its active kernel.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'rank': exact_rank,
                      'cokernel_duals': duals}))


if __name__ == '__main__':
    main()
