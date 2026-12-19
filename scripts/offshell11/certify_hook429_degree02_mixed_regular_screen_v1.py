#!/usr/bin/env python3
"""Exact constant-source mixed kernel through hook radical degree two."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, add_block, kernel, primitive


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
K0 = BASE / 'hook429_k0_physical_operator_v1.json'
W0 = BASE / 'hook429_k0_k1_wedge_v1.json'
K1 = BASE / 'hook429_k1_active_factor_v1.json'
W1 = BASE / 'hook429_k1_k2_wedge_v1.json'
C1 = BASE / 'hook429_k1_k0_contraction_v1.json'
K2 = BASE / 'hook429_k2_active_factor_v1.json'
N2 = BASE / 'hook429_k2_scalar_normalization_v1.json'
W2 = BASE / 'hook429_k2_k3_wedge_v1.json'
PREVIOUS = BASE / 'hook429_low_degree_regular_identity_v1.json'
OUT = BASE / 'hook429_degree02_mixed_regular_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(matrix, vector):
    return [sum((value * vector[j] for j, value in enumerate(row)), ZERO)
            for row in matrix]


def main():
    paths = (MATRIX, K0, W0, K1, W1, C1, K2, N2, W2, PREVIOUS)
    old, k0, w0, k1, w1, c1, k2, n2, w2, previous = [
        json.loads(path.read_text()) for path in paths]
    assert all(data['passed'] for data in
               (old, k0, w0, k1, w1, c1, k2, n2, w2, previous))
    assert w2['shape'] == [24, 16]
    assert [block['source_columns'] for block in k2['blocks']] == [9, 7]
    zero = [[ZERO for _ in range(47)] for _ in range(50)]
    first = [[ZERO for _ in range(47)] for _ in range(50)]
    for row, col, power, rn, rd, inn, ind in old['entries']:
        if col >= 20:
            continue
        assert row < 50 and power in (0, 1)
        target = zero if power == 0 else first
        target[row][col] = target[row][col] + G(
            Fraction(rn, rd), Fraction(inn, ind))
    add_block(zero, 0, 20, k0['attempts'][0]['coefficient_matrix'], 1)
    add_block(zero, 2, 20, w0['coefficient_numerators'],
              w0['coefficient_denominator'])
    add_block(zero, 2, 22, k1['coefficient_numerators'],
              k1['coefficient_denominator'])
    for offset, block in zip((10, 18), w1['blocks']):
        add_block(zero, offset, 22, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    for row_offset, col_offset, block in zip((10, 18), (31, 40), k2['blocks']):
        add_block(zero, row_offset, col_offset, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    for offset, block in zip((26, 40), w2['blocks']):
        add_block(zero, offset, 31, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    add_block(first, 0, 22, c1['coefficient_numerators'],
              c1['coefficient_denominator'])
    normalized = [[[real, 0] for real in row]
                  for row in n2['normalized_k2_to_k1_contraction_numerators']]
    add_block(first, 2, 31, normalized,
              n2['normalized_k2_to_k1_contraction_denominator'])
    old_only_rank = kernel([row[:20] for row in zero])[0]
    hook_only_rank = kernel([row[20:] for row in zero])[0]
    rank0, _, null_basis = kernel(zero)
    rank_regular, _, regular_basis = kernel(zero + first)
    assert old_only_rank == 20
    assert hook_only_rank >= 26
    assert rank_regular >= rank0
    previous_vector = [G(Fraction(r), Fraction(i)) for r, i in
                       previous['source_gaussian_integers']]
    embedded = previous_vector[:7] + [ZERO] * 13 + previous_vector[7:] + [ZERO] * 16
    assert len(embedded) == 47
    assert not any(multiply(zero, embedded))
    assert not any(multiply(first, embedded))
    primitive_basis = [primitive(vector)[1] for vector in regular_basis]
    assert all(any(r or i for r, i in vector[:20]) and
               any(r or i for r, i in vector[20:]) for vector in primitive_basis)
    assert any(any(r or i for r, i in vector[7:20]) for vector in primitive_basis)
    report = {
        'schema': 'hook429_degree02_mixed_regular_screen_v1', 'passed': True,
        'near_null_parameter': 'p=v1+s*w1',
        'source_degree_range': [0, 2], 'target_degree_range': [0, 3],
        'matrix_shape': [50, 47], 'old_columns': 20, 'hook_columns': 27,
        'old_only_null_rank': old_only_rank,
        'hook_only_null_rank': hook_only_rank,
        'constant_coefficient_rank': rank0,
        'constant_coefficient_kernel_dimension': len(null_basis),
        'constant_source_polynomial_rank': rank_regular,
        'constant_source_polynomial_kernel_dimension': len(regular_basis),
        'constant_source_primitive_kernel_basis': [
            [list(pair) for pair in vector] for vector in primitive_basis],
        'constant_source_kernel_supports': [
            {'old': [j for j in range(20) if vector[j] != (0, 0)],
             'hook': [j - 20 for j in range(20, 47)
                      if vector[j] != (0, 0)]}
            for vector in primitive_basis],
        'previous_regular_identity_embedded_and_verified': True,
        'null_kernel_first_order_residual_supports': [
            sum(bool(z) for z in multiply(first, vector)) for vector in null_basis],
        'boundary': 'Exact degree-zero/one/two source screen only. It classifies s-independent source vectors, not s-dependent polynomial lifts, higher-degree source corrections, Fhat image, source condition, gauge descent or irreducibility.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*paths, Path(add_block.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [rank0, rank_regular],
                      'kernel_dimensions': [len(null_basis), len(regular_basis)],
                      'first_order_residuals': report['null_kernel_first_order_residual_supports']}))


if __name__ == '__main__':
    main()
