#!/usr/bin/env python3
"""Exact codimension-one degree-two active target functional."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel, primitive
from certify_hook429_k3_parity_eligible_active_intersection_v1 import rank_mod


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_ACTIVE = OLD / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
HOOK_ACTIVE = BASE / 'hook429_k2_active_factor_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'hook429_k2_active_cokernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old, hook, index = [json.loads(path.read_text()) for path in
                        (OLD_ACTIVE, HOOK_ACTIVE, INDEX)]
    assert all(data['passed'] for data in (old, hook, index))
    assert len(index['source_line_ids'][7:20]) == 13
    assert len(index['target_line_ids'][10:26]) == 16
    matrix = [[ZERO for _ in range(29)] for _ in range(16)]
    for row, col, real, imaginary, denominator in old['entries']:
        if 10 <= row < 26 and 7 <= col < 20:
            matrix[row - 10][col - 7] = G(
                Fraction(real, denominator),
                Fraction(imaginary, denominator))
    row_offset = col_offset = 0
    for block in hook['blocks']:
        for row, line in enumerate(block['coefficient_numerators']):
            for col, (real, imaginary) in enumerate(line):
                matrix[row_offset + row][13 + col_offset + col] = G(
                    Fraction(real, block['coefficient_denominator']),
                    Fraction(imaginary, block['coefficient_denominator']))
        row_offset += block['target_rows']
        col_offset += block['source_columns']
    assert (row_offset, col_offset) == (16, 16)
    rank = kernel(matrix)[0]
    left_rank, _, basis = kernel([list(column) for column in zip(*matrix)])
    assert rank == left_rank == 15 and len(basis) == 1
    functional, _ = primitive(basis[0])
    assert all(not sum((functional[row] * matrix[row][col]
                        for row in range(16)), ZERO) for col in range(29))
    modular = {}
    for prime, imaginary_unit in ((65521, 24297), (65537, 256)):
        assert imaginary_unit * imaginary_unit % prime == prime - 1
        assert rank_mod(matrix, prime, imaginary_unit) == 15
        modular[str(prime)] = 15
    report = {
        'schema': 'hook429_k2_active_cokernel_v1',
        'passed': True,
        'matrix_shape': [16, 29],
        'exact_rank': 15,
        'independent_modular_ranks': modular,
        'left_cokernel_functional': [
            [row, value.r.numerator, value.r.denominator,
             value.i.numerator, value.i.denominator]
            for row, value in enumerate(functional) if value],
        'exact_functional_times_matrix_zero': True,
        'proof': 'The archived old 16-by-13 degree-two active block and the certified hook 16-by-16 block are joined in the common target order. Exact Gaussian-rational elimination gives rank 15 and a one-dimensional left kernel, verified at two Gaussian primes. The displayed primitive functional annihilates every one of the 29 source columns exactly.',
        'boundary': 'This functional is a potential obstruction to an s-linear lower-degree correction of a degree-three head. No degree-three-to-two contraction has yet been paired with it. Its existence alone does not obstruct regular lifting or prove a physical image.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (OLD_ACTIVE, HOOK_ACTIVE, INDEX, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'rank': rank,
                      'functional_support': len(report['left_cokernel_functional'])}))


if __name__ == '__main__':
    main()
