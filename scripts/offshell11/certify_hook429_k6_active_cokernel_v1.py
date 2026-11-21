#!/usr/bin/env python3
"""Exact two-row active cokernel at the sixth radical degree."""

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
HOOK_ACTIVE = BASE / 'hook429_k6_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k5_bands_v1.json'
CORRECTION = BASE / 'hook429_k3_k5_second_symbol_lift_v1.json'
OUT = BASE / 'hook429_k6_active_cokernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (INDEX, OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, CORRECTION)
    index, old, hook, wedge, correction = [json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (index, old, hook, wedge, correction))
    source = index['by_radical_degree'][6]
    assert source['target_row_start'] == 120 and source['target_rows'] == 46
    assert source['source_column_start'] == 95 and source['source_columns'] == 37
    assert wedge['wedge_shape'] == [46, 31]
    matrix = [[ZERO for _ in range(85)] for _ in range(46)]
    for row, col, real, imag, den in old['entries']:
        if 120 <= row < 166 and 95 <= col < 132:
            matrix[row - 120][col - 95] = G(Fraction(real, den), Fraction(imag, den))
    row_offset = col_offset = 0
    block_ranks = []
    for block in hook['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[row_offset + row][37 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        block_ranks.append([block['weight_doubled'], block['target_rows'],
                            kernel(matrix[row_offset:row_offset + block['target_rows']])[0]])
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (46, 48)
    exact_rank = kernel(matrix)[0]
    assert exact_rank == 44
    transpose = [[matrix[row][col] for row in range(46)] for col in range(85)]
    left = kernel(transpose)[2]
    duals = []
    for vector in left:
        _, raw = primitive(vector)
        duals.append([[row, real, imag] for row, (real, imag) in enumerate(raw)
                      if real or imag])
    assert duals == [[[12, 1, 0]], [[36, 1, 0]]]
    assert all(not any(matrix[row]) for row in (12, 36))
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 44, '65537': 44}
    report = {
        'schema': 'hook429_k6_active_cokernel_v1', 'passed': True,
        'matrix_shape': [46, 85], 'old_source_columns': 37,
        'hook_source_columns': 48, 'exact_rank': 44,
        'modular_ranks': modular, 'left_cokernel_duals': duals,
        'block_ranks': block_ranks,
        'necessary_degree6_wedge_rows': [12, 36],
        'degree5_old_wedge_available': True,
        'degree5_hook_wedge_available': False,
        'proof': 'The complete old and hook degree-six active-factor matrices join to rank 44 on 46 target rows over Gaussian rationals and two independent Gaussian primes. Rows 12 and 36 are identically zero. They span the exact active cokernel and lie in the [2,2,2,0] and [4,2,2,2] weight channels. A degree-five wedge can only be canceled by a degree-six active correction if both rows vanish. The old degree-five wedge is archived; the hook degree-five wedge is the missing computation.',
        'boundary': 'A necessary two-row degree-six gate, not the wedge residual or a degree-six lift decision. The fixed degree-five correction is one particular solution and may be adjusted within its active kernel.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'rank': exact_rank,
                      'cokernel_rows': [12, 36]}))


if __name__ == '__main__':
    main()
