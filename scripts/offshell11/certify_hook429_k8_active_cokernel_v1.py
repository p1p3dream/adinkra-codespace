#!/usr/bin/env python3
"""Exact seven-dimensional degree-eight active cokernel."""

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
HOOK_ACTIVE = BASE / 'hook429_k8_active_factor_v1.json'
OLD_WEDGE = OLD / 'coupled_vector_320_factorized_scalar_k7_bands_v1.json'
PRIOR = BASE / 'hook429_k3_k7_full_symbol_lift_v1.json'
OUT = BASE / 'hook429_k8_active_cokernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (INDEX, OLD_ACTIVE, HOOK_ACTIVE, OLD_WEDGE, PRIOR)
    index, old, hook, wedge, prior = [json.loads(p.read_text()) for p in paths]
    assert all(x['passed'] for x in (index, old, hook, wedge, prior))
    band = index['by_radical_degree'][8]
    assert band['source_column_start'] == 173 and band['source_columns'] == 47
    assert band['target_row_start'] == 220 and band['target_rows'] == 56
    assert wedge['wedge_shape'] == [56, 41]
    matrix = [[ZERO for _ in range(107)] for _ in range(56)]
    for row, col, real, imag, den in old['entries']:
        if 220 <= row < 276 and 173 <= col < 220:
            matrix[row - 220][col - 173] = G(Fraction(real, den),
                                              Fraction(imag, den))
    row_offset = col_offset = 0
    blocks = []
    for block in hook['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imag) in enumerate(line):
                matrix[row_offset + row][47 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imag, block['coefficient_denominator']))
        rank = kernel(matrix[row_offset:row_offset + block['target_rows']])[0] \
               if block['target_rows'] else 0
        blocks.append([block['weight_doubled'], block['target_rows'],
                       block['source_columns'], rank])
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (56, 60)
    rank = kernel(matrix)[0]
    assert rank == 49
    left = kernel([[matrix[row][col] for row in range(56)]
                   for col in range(107)])[2]
    duals = []
    for vector in left:
        _, raw = primitive(vector)
        duals.append([[row, real, imag] for row, (real, imag) in
                      enumerate(raw) if real or imag])
    expected = [[[1, 1, 0]], [[2, 63, 0], [5, 14, 0], [7, -2, 0]],
                [[12, 1, 0]], [[26, 1, 0]], [[42, 1, 0]],
                [[50, 1, 0]], [[54, 1, 0]]]
    assert duals == expected
    modular = {str(prime): rank_mod(matrix, prime, unit)
               for prime, unit in ((65521, 24297), (65537, 256))}
    assert modular == {'65521': 49, '65537': 49}
    report = {
        'schema': 'hook429_k8_active_cokernel_v1', 'passed': True,
        'matrix_shape': [56, 107], 'old_source_columns': 47,
        'hook_source_columns': 60, 'exact_rank': rank,
        'modular_ranks': modular, 'block_ranks': blocks,
        'left_cokernel_duals': duals,
        'degree7_old_wedge_available': True,
        'degree7_hook_wedge_available': False,
        'proof': 'The complete old and hook degree-eight active matrices join to rank 49 on 56 target rows over Gaussian rationals and two independent Gaussian primes. Seven exact left-cokernel functionals are displayed. A degree-seven wedge can be lifted only if every pairing vanishes. The old wedge is archived and the hook wedge remains to be calculated.',
        'boundary': 'A necessary seven-functional degree-eight gate, not a wedge residual or a degree-eight lift decision. The saved degree-seven correction is one particular solution and may be adjusted within its active kernel.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p)
                         for p in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), 'rank': rank,
                      'cokernel_dimension': len(duals)}))


if __name__ == '__main__':
    main()
