#!/usr/bin/env python3
"""Exact mixed null-fibre relation through radical source degree one."""

import hashlib
import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
K0 = BASE / 'hook429_k0_physical_operator_v1.json'
W0 = BASE / 'hook429_k0_k1_wedge_v1.json'
K1 = BASE / 'hook429_k1_active_factor_v1.json'
W1 = BASE / 'hook429_k1_k2_wedge_v1.json'
OUT = BASE / 'hook429_low_degree_mixed_null_relation_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@dataclass(frozen=True)
class G:
    r: Fraction = Fraction(0)
    i: Fraction = Fraction(0)

    def __bool__(self):
        return bool(self.r or self.i)

    def __add__(self, other):
        return G(self.r + other.r, self.i + other.i)

    def __sub__(self, other):
        return G(self.r - other.r, self.i - other.i)

    def __neg__(self):
        return G(-self.r, -self.i)

    def __mul__(self, other):
        return G(self.r * other.r - self.i * other.i,
                 self.r * other.i + self.i * other.r)

    def __truediv__(self, other):
        norm = other.r * other.r + other.i * other.i
        return G((self.r * other.r + self.i * other.i) / norm,
                 (self.i * other.r - self.r * other.i) / norm)


ZERO = G()
ONE = G(Fraction(1))


def add_block(matrix, row_offset, col_offset, values, denominator):
    for row, line in enumerate(values):
        for col, (real, imag) in enumerate(line):
            if real or imag:
                matrix[row_offset + row][col_offset + col] = (
                    matrix[row_offset + row][col_offset + col] +
                    G(Fraction(real, denominator), Fraction(imag, denominator)))


def kernel(matrix):
    work = [row.copy() for row in matrix]
    width = len(work[0])
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((r for r in range(rank, len(work)) if work[r][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        value = work[rank][col]
        work[rank] = [z / value for z in work[rank]]
        for row in range(len(work)):
            if row != rank and work[row][col]:
                factor = work[row][col]
                work[row] = [work[row][j] - factor * work[rank][j]
                             for j in range(width)]
        pivots.append(col)
        rank += 1
    free = [col for col in range(width) if col not in pivots]
    basis = []
    for col in free:
        vector = [ZERO] * width
        vector[col] = ONE
        for row, lead in reversed(list(enumerate(pivots))):
            vector[lead] = -sum((work[row][j] * vector[j]
                                 for j in range(lead + 1, width)), ZERO)
        basis.append(vector)
    return rank, pivots, basis


def primitive(vector):
    denominator = math.lcm(*(z.r.denominator for z in vector),
                           *(z.i.denominator for z in vector))
    raw = [(int(z.r * denominator), int(z.i * denominator)) for z in vector]
    divisor = math.gcd(*(value for pair in raw for value in pair))
    assert divisor > 0
    raw = [(r // divisor, i // divisor) for r, i in raw]
    first = next(pair for pair in raw if pair != (0, 0))
    if first[0] < 0 or (first[0] == 0 and first[1] < 0):
        raw = [(-r, -i) for r, i in raw]
    return [G(Fraction(r), Fraction(i)) for r, i in raw], raw


def main():
    old = json.loads(MATRIX.read_text())
    index = json.loads(INDEX.read_text())
    k0 = json.loads(K0.read_text())
    w0 = json.loads(W0.read_text())
    k1 = json.loads(K1.read_text())
    w1 = json.loads(W1.read_text())
    assert all(x['passed'] for x in (old, index, k0, w0, k1, w1))
    degree = index['by_radical_degree']
    assert [(x['source_columns'], x['target_rows']) for x in degree[:3]] == [
        (2, 2), (5, 8), (13, 16)]
    assert w0['shape'] == [8, 2] and w1['shape'] == [16, 9]
    matrix = [[ZERO for _ in range(18)] for _ in range(26)]
    for row, col, power, rn, rd, inn, ind in old['entries']:
        if col < 7:
            assert row < 26
            if power == 0:
                matrix[row][col] = matrix[row][col] + G(
                    Fraction(rn, rd), Fraction(inn, ind))
    add_block(matrix, 0, 7, k0['attempts'][0]['coefficient_matrix'], 1)
    add_block(matrix, 2, 7, w0['coefficient_numerators'],
              w0['coefficient_denominator'])
    add_block(matrix, 2, 9, k1['coefficient_numerators'],
              k1['coefficient_denominator'])
    add_block(matrix, 10, 9, w1['blocks'][0]['coefficient_numerators'],
              w1['blocks'][0]['coefficient_denominator'])
    add_block(matrix, 18, 9, w1['blocks'][1]['coefficient_numerators'],
              w1['blocks'][1]['coefficient_denominator'])
    rank, pivots, basis = kernel(matrix)
    assert rank == 17 and pivots == list(range(17)) and len(basis) == 1
    vector, raw = primitive(basis[0])
    residual = [sum((matrix[row][col] * vector[col]
                     for col in range(18)), ZERO) for row in range(26)]
    assert all(not z for z in residual)
    old_support = [j for j in range(7) if vector[j]]
    hook_support = [j - 7 for j in range(7, 18) if vector[j]]
    assert old_support and hook_support
    # The hook-only and old-only restrictions are independently injective here.
    assert kernel([row[:7] for row in matrix])[0] == 7
    assert kernel([row[7:] for row in matrix])[0] == 11
    report = {
        'schema': 'hook429_low_degree_mixed_null_relation_v1',
        'passed': True,
        'momentum_specialization': 's=0',
        'shape': [26, 18],
        'old_source_columns': 7,
        'hook_source_columns': 11,
        'exact_rank': rank,
        'exact_kernel_dimension': 1,
        'pivot_columns': pivots,
        'primitive_kernel_gaussian_integers': [list(pair) for pair in raw],
        'old_source_support': old_support,
        'hook_source_support': hook_support,
        'all_26_residuals_zero': True,
        'old_restricted_rank': 7,
        'hook_restricted_rank': 11,
        'boundary': 'An explicit mixed projected-constraint relation at the null special fibre, with source radical degrees zero and one. No regular near-null lift, intrinsic physical readout, odd16 closure, gauge descent or off-shell irreducibility is claimed.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (MATRIX, INDEX, K0, W0, K1, W1, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': rank, 'old_support': old_support,
                      'hook_support': hook_support,
                      'coefficients': raw}))


if __name__ == '__main__':
    main()
