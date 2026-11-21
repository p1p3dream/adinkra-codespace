#!/usr/bin/env python3
"""Lift all five degree-two null relations to polynomial mixed identities."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, add_block, kernel, primitive
from certify_hook429_degree02_mixed_regular_screen_v1 import (
    MATRIX, K0, W0, K1, W1, C1, K2, N2, W2, multiply)


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SCREEN = BASE / 'hook429_degree02_mixed_regular_screen_v1.json'
MODULAR = BASE / 'hook429_degree02_modular_replay_v1.json'
OUT = BASE / 'hook429_degree02_polynomial_lifts_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (MATRIX, K0, W0, K1, W1, C1, K2, N2, W2, SCREEN, MODULAR)
    old, k0, w0, k1, w1, c1, k2, n2, w2, screen, modular = [
        json.loads(path.read_text()) for path in paths]
    assert all(value['passed'] for value in
               (old, k0, w0, k1, w1, c1, k2, n2, w2, screen, modular))
    m0 = [[ZERO for _ in range(47)] for _ in range(50)]
    m1 = [[ZERO for _ in range(47)] for _ in range(50)]
    for row, col, power, rn, rd, inn, ind in old['entries']:
        if col >= 20:
            continue
        assert row < 50 and power in (0, 1)
        matrix = m0 if power == 0 else m1
        matrix[row][col] = matrix[row][col] + G(
            Fraction(rn, rd), Fraction(inn, ind))
    add_block(m0, 0, 20, k0['attempts'][0]['coefficient_matrix'], 1)
    add_block(m0, 2, 20, w0['coefficient_numerators'], w0['coefficient_denominator'])
    add_block(m0, 2, 22, k1['coefficient_numerators'], k1['coefficient_denominator'])
    for offset, block in zip((10, 18), w1['blocks']):
        add_block(m0, offset, 22, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    for row_offset, col_offset, block in zip((10, 18), (31, 40), k2['blocks']):
        add_block(m0, row_offset, col_offset, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    for offset, block in zip((26, 40), w2['blocks']):
        add_block(m0, offset, 31, block['coefficient_numerators'],
                  block['coefficient_denominator'])
    add_block(m1, 0, 22, c1['coefficient_numerators'],
              c1['coefficient_denominator'])
    normalized = [[[real, 0] for real in row]
                  for row in n2['normalized_k2_to_k1_contraction_numerators']]
    add_block(m1, 2, 31, normalized,
              n2['normalized_k2_to_k1_contraction_denominator'])
    rank0, pivots, basis = kernel(m0)
    assert rank0 == screen['constant_coefficient_rank'] == 42
    assert len(basis) == screen['constant_coefficient_kernel_dimension'] == 5
    solutions = []
    for v0 in basis:
        defect = multiply(m1, v0)
        if any(defect):
            augmented = [row + [defect[i]] for i, row in enumerate(m0)]
            augmented_rank, _, augmented_basis = kernel(augmented)
            assert augmented_rank == rank0
            selected = next(vector for vector in augmented_basis if vector[-1])
            v1 = [z / selected[-1] for z in selected[:-1]]
        else:
            v1 = [ZERO] * 47
        assert not any(a + b for a, b in zip(multiply(m0, v1), defect))
        assert not any(multiply(m1, v1))
        primitive_vector, raw = primitive(v0 + v1)
        lead, correction = primitive_vector[:47], primitive_vector[47:]
        assert not any(multiply(m0, lead))
        assert not any(a + b for a, b in
                       zip(multiply(m0, correction), multiply(m1, lead)))
        assert not any(multiply(m1, correction))
        assert any(lead[:20]) and any(lead[20:])
        solutions.append({
            'constant_source_gaussian_integers': [list(pair) for pair in raw[:47]],
            's_source_gaussian_integers': [list(pair) for pair in raw[47:]],
            'constant_support': [j for j in range(47) if lead[j]],
            's_support': [j for j in range(47) if correction[j]],
            'zero_constant_linear_quadratic_residuals': [0, 0, 0],
        })
    assert len(solutions) == 5
    assert sorted(len(item['s_support']) for item in solutions) == [0, 2, 2, 3, 3]
    report = {
        'schema': 'hook429_degree02_polynomial_lifts_v1', 'passed': True,
        'near_null_parameter': 'p=v1+s*w1',
        'coefficient_ring': 'Q(i)[s]',
        'source_degree_range': [0, 2], 'target_degree_range': [0, 3],
        'matrix_shape': [50, 47],
        'null_rank': rank0, 'null_kernel_dimension': len(basis),
        'null_pivot_columns': pivots,
        'polynomial_source_degree_bound': 1,
        'polynomial_identity_count': len(solutions),
        'solutions': solutions,
        'generic_rank_exact': 42,
        'near_null_local_kernel_free_rank': 5,
        'proof': 'The exact null matrix has rank 42, so a 42-minor is a unit at s=0 and generic rank is at least 42. Five polynomial source vectors with independent null reductions annihilate the constant, linear and quadratic coefficients of M(s)(v0+s*v1), so generic rank is at most 42. The local kernel is free of rank five and the five displayed sections form a basis at the near-null local ring.',
        'boundary': 'Complete fixed physical-factor Spin9-scalar kernel only for source degrees at most two and the specified old-plus-hook parent. This does not establish intrinsic Fhat image, old C_sigma membership, incoming charge/gauge descent, global Lorentz-polynomial sections or off-shell irreducibility.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (*paths, Path(add_block.__code__.co_filename).resolve(),
                          Path(multiply.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'polynomial_identities': len(solutions),
                      's_support_sizes': [len(item['s_support']) for item in solutions]}))


if __name__ == '__main__':
    main()
