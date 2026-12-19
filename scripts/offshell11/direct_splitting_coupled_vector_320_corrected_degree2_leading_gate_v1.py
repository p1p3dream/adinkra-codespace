#!/usr/bin/env python3
"""Exact first and second lift gates for the actual degree-two factor kernels."""

import hashlib
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
MATRIX = BASE / 'coupled_vector_320_normalized_scalar_first64_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
RANKS = BASE / 'coupled_vector_320_fk_lowdegree_rank_audit_v2.json'
CORRECTION = BASE / 'coupled_vector_320_fk_degree2_old_kernel_correction_v1.json'
OUT = BASE / 'coupled_vector_320_corrected_degree2_leading_gate_v1.json'
F = Fraction


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(matrix):
    a = [list(row) for row in matrix]
    n, m = len(a), len(a[0])
    pivots = []
    rank = 0
    for col in range(m):
        pivot = next((i for i in range(rank, n) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        a[rank] = [z / value for z in a[rank]]
        for i in range(n):
            if i != rank and a[i][col]:
                value = a[i][col]
                a[i] = [z - value * w for z, w in zip(a[i], a[rank])]
        pivots.append(col)
        rank += 1
        if rank == n:
            break
    return a, pivots


def rank(matrix):
    return len(rref(matrix)[1])


def solve(matrix, target):
    columns = len(matrix[0])
    rows, pivots = rref([row + [z] for row, z in zip(matrix, target)])
    assert columns not in pivots
    solution = [F(0)] * columns
    for i, col in enumerate(pivots):
        solution[col] = rows[i][columns]
    assert product(matrix, solution) == target
    return solution


def kernel(matrix):
    columns = len(matrix[0])
    rows, pivots = rref(matrix)
    result = []
    for free in range(columns):
        if free in pivots:
            continue
        vector = [F(0)] * columns
        vector[free] = 1
        for i, pivot in enumerate(pivots):
            vector[pivot] = -rows[i][free]
        assert product(matrix, vector) == [0] * len(matrix)
        result.append(vector)
    return result


def product(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector)) for row in matrix]


def dual(matrix):
    return kernel([list(column) for column in zip(*matrix)])


def primitive(vector):
    denominator = lcm(*(z.denominator for z in vector))
    integers = [int(z * denominator) for z in vector]
    common = gcd(*integers)
    assert common > 0
    return [z // common for z in integers]


def extract(entries, index, target_degree, source_degree, kind):
    target = index[target_degree]
    source = index[source_degree]
    matrix = [[F(0) for _ in range(source['source_columns'])]
              for _ in range(target['target_rows'])]
    for row, col, power, real, real_den, imag, imag_den in entries:
        if power != 0:
            continue
        if not (target['target_row_start'] <= row <
                target['target_row_start'] + target['target_rows']):
            continue
        if not (source['source_column_start'] <= col <
                source['source_column_start'] + source['source_columns']):
            continue
        if kind == 'active':
            assert real == 0
            value = F(imag, imag_den)
        else:
            assert imag == 0
            value = F(real, real_den)
        matrix[row - target['target_row_start']][
            col - source['source_column_start']] += value
    return matrix


def main():
    matrix = json.loads(MATRIX.read_text())
    index = json.loads(INDEX.read_text())['by_radical_degree']
    ranks = json.loads(RANKS.read_text())['blocks']
    correction = json.loads(CORRECTION.read_text())
    assert matrix['passed'] and correction['passed']
    entries = matrix['entries']
    active3 = extract(entries, index, 3, 3, 'active')
    wedge2 = extract(entries, index, 3, 2, 'wedge')
    active4 = extract(entries, index, 4, 4, 'active')
    wedge3 = extract(entries, index, 4, 3, 'wedge')
    kernels = [ranks[1]['primitive_kernel_basis'][0] + [0] * 8]
    kernels += [[0] * 5 + x for x in ranks[2]['primitive_kernel_basis']]
    assert len(kernels) == 3 and all(len(x) == 13 for x in kernels)
    assert rank(active3) == 17 and rank(active4) == 21
    wedge_images = [product(wedge2, vector) for vector in kernels]
    first_ranks = [rank([row + [image[i]]
                         for i, row in enumerate(active3)])
                   for image in wedge_images]
    assert first_ranks == [18, 17, 17]
    first_joint_rank = rank([row + [image[i] for image in wedge_images]
                             for i, row in enumerate(active3)])
    assert first_joint_rank == 18
    first_separators = [primitive(vector) for vector in dual(active3)
                        if sum(a * b for a, b in zip(vector,
                                                      wedge_images[0]))]
    first_separator = min(first_separators, key=lambda x: sum(bool(z) for z in x))
    assert product([first_separator], wedge_images[0])[0]
    assert all(product([first_separator], row)[0] == 0
               for row in zip(*active3))

    particular = [solve(active3, image) for image in wedge_images[1:]]
    homogeneous = kernel(active3)
    assert len(homogeneous) == 2
    homogeneous_images = [product(wedge3, vector) for vector in homogeneous]
    second_base = [row + [image[i] for image in homogeneous_images]
                   for i, row in enumerate(active4)]
    assert rank(second_base) == 22
    residuals = [product(wedge3, vector) for vector in particular]
    individual_second_ranks = [rank([row + [residual[i]]
                                     for i, row in enumerate(second_base)])
                               for residual in residuals]
    joint_second_rank = rank([row + [residual[i] for residual in residuals]
                              for i, row in enumerate(second_base)])
    assert individual_second_ranks == [23, 23]
    assert joint_second_rank == 24
    left = [primitive(vector) for vector in dual(second_base)]
    pairs = [(i, j) for i in range(len(left)) for j in range(i + 1, len(left))
             if (product([left[i]], residuals[0])[0] *
                 product([left[j]], residuals[1])[0] -
                 product([left[i]], residuals[1])[0] *
                 product([left[j]], residuals[0])[0])]
    assert pairs
    i, j = min(pairs, key=lambda ij: sum(bool(z) for z in left[ij[0]]) +
                   sum(bool(z) for z in left[ij[1]]))
    separators = [left[i], left[j]]
    rational_pairings = [[product([vector], residual)[0]
                          for residual in residuals] for vector in separators]
    pairings = [[[value.numerator, value.denominator] for value in row]
                for row in rational_pairings]
    determinant = (rational_pairings[0][0] * rational_pairings[1][1] -
                   rational_pairings[0][1] * rational_pairings[1][0])
    assert determinant
    assert all(all(product([vector], row)[0] == 0 for row in zip(*second_base))
               for vector in separators)
    first_pairing = product([first_separator], wedge_images[0])[0]
    report = {
        'schema': 'coupled-vector-320-corrected-degree2-leading-gate-v1',
        'passed': True,
        'actual_degree2_factor_kernel_vectors': kernels,
        'degree3_active_rank': 17,
        'first_lift_augmented_ranks_36_84a_84b': first_ranks,
        'first_lift_joint_augmented_rank': first_joint_rank,
        'first_lift_36_left_separator': first_separator,
        'first_lift_36_separator_pairing': [first_pairing.numerator,
                                           first_pairing.denominator],
        'degree3_homogeneous_kernel_dimension': len(homogeneous),
        'degree3_particular_preimages_84': [
            [[z.numerator, z.denominator] for z in vector]
            for vector in particular],
        'degree4_active_rank': 21,
        'degree4_active_plus_homogeneous_rank': 22,
        'second_lift_individual_augmented_ranks_84': individual_second_ranks,
        'second_lift_joint_augmented_rank_84': joint_second_rank,
        'second_lift_left_separators': separators,
        'second_lift_separator_pairing_matrix': pairings,
        'second_lift_pairing_determinant': [determinant.numerator,
                                            determinant.denominator],
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (MATRIX, INDEX, RANKS, CORRECTION, Path(__file__))},
        'boundary': 'No nonzero actual degree-two diagonal kernel direction extends through the next two special-fibre radical equations: the 36 is obstructed at degree three; the two 84 directions have independent degree-four obstructions after all degree-three homogeneous shifts and degree-four source columns. This excludes leading degree two in the scalar invariant sector, not arbitrary leading degree or the coupled parent.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [17, *first_ranks, 22,
                                *individual_second_ranks, joint_second_rank],
                      'separator_determinant': str(determinant)}))


if __name__ == '__main__':
    main()
