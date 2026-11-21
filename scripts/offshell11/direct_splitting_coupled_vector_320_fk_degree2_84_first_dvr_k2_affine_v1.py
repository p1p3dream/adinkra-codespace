#!/usr/bin/env python3
"""First regular-DVR affine image screen at radical degree two."""

import collections
import gzip
import hashlib
import itertools
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE3 = BASE / 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json.gz'
SOURCE3_MANIFEST = BASE / 'coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json'
HOMOGENEOUS = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json.gz'
HOMOGENEOUS_MANIFEST = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json'
SOURCE1 = BASE / 'coupled_vector_320_source_scalar_n1_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k2_v1.json'
TARGET = BASE / 'coupled_vector_320_even_factor_36_84_physical_v1.json'
FACTOR = BASE / 'coupled_vector_320_fk_degree2_factor_block_v1.json'
FIRST = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_k1_full_replay_v1.json'
SPLIT = BASE / 'coupled_vector_320_fk_dvr_gram_split_v1.json'
RULE = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_k2_affine_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix):
    a = [[Fraction(int(x)) for x in row] for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        z = a[r][j]
        a[r] = [x / z for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][j]:
                z = a[i][j]
                a[i] = [x - z * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def left_separator(matrix, rhs):
    from math import gcd, lcm
    n = len(matrix)
    work = [[Fraction(int(x)) for x in row] for row in matrix]
    transform = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    r = 0
    for col in range(len(matrix[0])):
        pivot = next((i for i in range(r, n) if work[i][col]), None)
        if pivot is None:
            continue
        work[r], work[pivot] = work[pivot], work[r]
        transform[r], transform[pivot] = transform[pivot], transform[r]
        value = work[r][col]
        work[r] = [x / value for x in work[r]]
        transform[r] = [x / value for x in transform[r]]
        for i in range(n):
            if i != r and work[i][col]:
                value = work[i][col]
                work[i] = [x - value * y for x, y in zip(work[i], work[r])]
                transform[i] = [x - value * y for x, y in zip(transform[i], transform[r])]
        r += 1
    candidates = [(sum(x * y for x, y in zip(v, rhs)), v)
                  for row, v in zip(work, transform) if not any(row)]
    nonzero = [(pairing, v) for pairing, v in candidates if pairing]
    assert nonzero
    pairing, vector = min(nonzero, key=lambda item: sum(bool(z) for z in item[1]))
    den = lcm(*(z.denominator for z in vector))
    integer = [int(z * den) for z in vector]
    divisor = gcd(*integer)
    integer = [x // divisor for x in integer]
    assert all(sum(integer[i] * matrix[i][j] for i in range(n)) == 0
               for j in range(len(matrix[0])))
    return integer, sum(x * y for x, y in zip(integer, rhs))


def main():
    manifest = json.loads(SOURCE3_MANIFEST.read_text())
    assert manifest['passed'] and manifest['payload_sha256'] == sha(SOURCE3)
    homogeneous_manifest = json.loads(HOMOGENEOUS_MANIFEST.read_text())
    assert homogeneous_manifest['passed'] and homogeneous_manifest['payload_sha256'] == sha(HOMOGENEOUS)
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE1, RADICAL, TARGET, FACTOR, FIRST, SPLIT, RULE))
    payload = json.loads(gzip.decompress(SOURCE3.read_bytes()))
    homogeneous = json.loads(gzip.decompress(HOMOGENEOUS.read_bytes()))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    highest = json.loads(RADICAL.read_text())['irreps']
    ell = [{tuple(sorted(15 - a for a in indices)): -value
            for indices, value in block['basis_support']}
           for block in highest]
    assert ell == [{(12, 15): 1, (13, 14): -1}, {(14, 15): -1}]
    relevant = set().union(*(set(e) for e in ell))
    raw_join = np.array(struct.unpack_from('<2048q', physical.JOIN.read_bytes(), 176))
    raw_join = raw_join.reshape(32, 32, 2)
    join = raw_join[..., 0] + 1j * raw_join[..., 1]
    g, c, gamma, metric, dual = operator.frame()
    spinor_metric = np.fliplr(np.diag(phase))
    assert np.array_equal((-c @ g[6])[:16, :16], -spinor_metric)
    assert not np.any((-c @ g[1])[:16, :16])
    cache = {}

    def projected(kind, axes):
        key = (kind, axes)
        if key not in cache:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128) for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            cache[key], _ = operator.jet.project(raw, dual, metric)
        return cache[key]

    # Primitive odd-source terms are in abstract vector x spinor coordinates.
    # Retain only triples whose contraction can reach the two k2 highests.
    def contraction_output(blocks, multipliers):
        terms = collections.defaultdict(int)
        for multiplier, block in zip(multipliers, blocks):
            for kind, axes, v, a, rad, value in block['primitive_coefficients']:
                rad = tuple(rad)
                if any(pair in itertools.combinations(rad, 2) for pair in relevant):
                    terms[(kind, tuple(axes), v, a, rad)] += multiplier * value
        terms = {k: v for k, v in terms.items() if v}
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for (kind, axes, v, a, rad), value in terms.items():
            radical_phase = phase[rad[0]] * phase[rad[1]] * phase[rad[2]]
            for ext, ev in source_frame.exterior_numerators(kind, axes).items():
                for j, vv in physical.vector_numerators(v):
                    if j >= 8:
                        continue
                    for beta_spin in range(16):
                        z = join[16 + beta_spin, a]
                        if z:
                            groups[(kind, ext, rad)][j * 16 + beta_spin] += (
                                value * ev * vv * phase[a] * radical_phase * z *
                                (8 if kind == 'vector' else 1))
        outputs = [np.zeros((11, 32, 128), np.complex128) for _ in ell]
        for (kind, axes, rad), vector in groups.items():
            for pos, beta in enumerate(rad):
                pair = tuple(x for i, x in enumerate(rad) if i != pos)
                if pair not in relevant:
                    continue
                scalar = (-1) ** pos
                for block, functional in enumerate(ell):
                    if pair not in functional:
                        continue
                    z = scalar * functional[pair]
                    for axis, matrix in enumerate(projected(kind, axes)):
                        if np.any(matrix[:, beta]):
                            outputs[block][axis] += z * np.outer(matrix[:, beta], vector)
        max_group = max((float(np.max(np.abs(x))) for x in groups.values()), default=0)
        return outputs, len(terms), len(groups), max_group

    out3, terms3, groups3, max_group3 = contraction_output(
        [b for case in payload['cases'] for b in case['blocks']],
        (8, 4, -21, -21))
    homogeneous_outputs = [contraction_output([block], [1])
                           for block in homogeneous['blocks']]

    # U1 baseline is i/5376*(-154*S1[0]-462*S1[3]); the old null-leg
    # homogeneous shift is proportional to S1[0]+S1[3]-21*S1[4].
    scalar1 = json.loads(SOURCE1.read_text())['basis']

    def wedge_output(coefficients):
        terms = collections.defaultdict(int)
        for coefficient, line in zip(coefficients, scalar1):
            if coefficient:
                for kind, axes, v, a, radical, value in line:
                    terms[(kind, tuple(axes), v, a, radical)] += coefficient * value
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for (kind, axes, v, a, radical), value in terms.items():
            if not value:
                continue
            for ext, ev in source_frame.exterior_numerators(kind, axes).items():
                for j, vv in physical.vector_numerators(v):
                    if j >= 8:
                        continue
                    for beta_spin in range(16):
                        z = join[16 + beta_spin, a]
                        if z:
                            groups[(kind, ext, radical)][j * 16 + beta_spin] += (
                                value * ev * vv * phase[a] * phase[radical] * z *
                                (8 if kind == 'vector' else 1))
        outputs = [np.zeros((11, 32, 128), np.complex128) for _ in ell]
        for (kind, axes, radical), vector in groups.items():
            for beta in range(16):
                new = 15 - beta
                if new == radical:
                    continue
                pair = tuple(sorted((radical, new)))
                if pair not in relevant:
                    continue
                sign = -1 if new > radical else 1
                scalar = -phase[beta] * sign
                for block, functional in enumerate(ell):
                    if pair not in functional:
                        continue
                    z = scalar * functional[pair]
                    for axis, matrix in enumerate(projected(kind, axes)):
                        if np.any(matrix[:, beta]):
                            outputs[block][axis] += z * np.outer(matrix[:, beta], vector)
        max_group = max((float(np.max(np.abs(x))) for x in groups.values()), default=0)
        return outputs, len(terms), len(groups), max_group

    baseline, terms1, groups1, max_group1 = wedge_output([-154, 0, 0, -462, 0])
    shift, shift_terms, shift_groups, max_group_shift = wedge_output([1, 0, 0, 1, -21])
    target = json.loads(TARGET.read_text())['target']
    factor = json.loads(FACTOR.read_text())['blocks']
    coordinates = []
    for outputs in (out3, baseline, shift,
                    homogeneous_outputs[0][0], homogeneous_outputs[1][0]):
        by_type = []
        for tensor, block in zip(outputs, target):
            x = np.zeros((tensor.size, len(block['lines'])), np.complex128)
            for col, line in enumerate(block['lines']):
                for axis, alpha, physical_index, real, imag in line['records']:
                    x[(axis * 32 + alpha) * 128 + physical_index, col] += complex(real, imag)
            rows = []
            for row in range(x.shape[0]):
                if np.any(x[row]) and np.linalg.matrix_rank(x[rows + [row]]) > len(rows):
                    rows.append(row)
                    if len(rows) == x.shape[1]:
                        break
            assert len(rows) == x.shape[1]
            numeric = np.linalg.solve(x[rows], tensor.reshape(-1)[rows])
            assert np.all(np.abs(numeric.imag) < 1e-7)
            rational = [Fraction(float(z.real)).limit_denominator(1 << 20)
                        for z in numeric]
            from math import lcm
            den = lcm(*(z.denominator for z in rational))
            num = np.array([complex(int(z * den)) for z in rational])
            if not np.array_equal(x @ num, den * tensor.reshape(-1)):
                residual = x @ num - den * tensor.reshape(-1)
                raise AssertionError(('target reconstruction',
                                      int(np.count_nonzero(residual)),
                                      float(np.max(np.abs(residual)))))
            by_type.append((num.astype(complex), den))
        coordinates.append(by_type)
    from math import lcm
    common = lcm(*(den for case in coordinates for _, den in case))
    arrays = [[np.rint((num * (common // den)).real).astype(np.int64)
               for num, den in case] for case in coordinates]
    defect = [arrays[0][i] + arrays[1][i] for i in range(2)]
    matrix = []
    for block, f in enumerate(factor):
        imag = [[z[1] for z in row] for row in f['coefficient_numerators']]
        assert all(z[0] == 0 for row in f['coefficient_numerators'] for z in row)
        for row in range(len(imag)):
            matrix.append(([0] * 5 if block else imag[row]) +
                          (imag[row] if block else [0] * 8) +
                          [int(arrays[2][block][row]),
                           int(arrays[3][block][row]),
                           int(arrays[4][block][row])])
    rhs = [int(z) for block in defect for z in block]
    base_rank = rank([row[:-3] for row in matrix])
    shift_rank = rank([row[:-2] for row in matrix])
    full_shift_rank = rank(matrix)
    joined_rank = rank([row + [y] for row, y in zip(matrix, rhs)])
    separator, pairing = left_separator(matrix, rhs)
    assert full_shift_rank == 11 and joined_rank == 12 and pairing != 0
    all_outputs = [out3, baseline, shift] + [x[0] for x in homogeneous_outputs]
    max_tensor = max(float(np.max(np.abs(tensor))) for case in all_outputs for tensor in case)
    max_projector = max(float(np.max(np.abs(m))) for matrices in cache.values() for m in matrices)
    # Every output component sums at most one selected contribution from each
    # physical tensor group at each of three contraction positions. This is
    # deliberately loose; it bounds all Gaussian-integer accumulation in double.
    max_group = max(max_group3, max_group1, max_group_shift,
                    *(x[3] for x in homogeneous_outputs))
    total_group_count = groups3 + groups1 + shift_groups + sum(x[2] for x in homogeneous_outputs)
    conservative_bound = int(3 * total_group_count * max_group * max_projector * 128)
    assert conservative_bound < 2 ** 53
    source3_pairing = sum(separator[i] * int(z) for i, z in enumerate(
        [z for block in arrays[0] for z in block]))
    source1_pairing = sum(separator[i] * int(z) for i, z in enumerate(
        [z for block in arrays[1] for z in block]))
    assert source3_pairing + source1_pairing == pairing
    assert all(sum(separator[i] * int(z) for i, z in enumerate(
               [z for block in arrays[j] for z in block])) == 0
               for j in (2, 3, 4))
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-first-dvr-k2-affine-v1',
        'passed': True,
        'first_s_target_radical_degree': 2,
        'source3_primitive_terms_relevant_to_highests': terms3,
        'source3_physical_tensor_groups': groups3,
        'homogeneous_degree3_terms_and_groups': [[x[1], x[2]] for x in homogeneous_outputs],
        'source1_baseline_terms_and_groups': [terms1, groups1],
        'source1_shift_terms_and_groups': [shift_terms, shift_groups],
        'common_target_coordinate_denominator': common,
        'defect_target_coordinates_by_type': [x.tolist() for x in defect],
        'homogeneous_shift_target_coordinates_by_type': [x.tolist() for x in arrays[2]],
        'degree3_homogeneous_target_coordinates_by_type': [
            [x.tolist() for x in arrays[j]] for j in (3, 4)],
        'active_image_rank': base_rank,
        'active_plus_degree0_homogeneous_shift_rank': shift_rank,
        'active_plus_all_three_homogeneous_shift_rank': full_shift_rank,
        'augmented_rank_with_first_s_defect': joined_rank,
        'degree2_first_order_affine_gate_passes': joined_rank == full_shift_rank,
        'exact_left_separator': separator,
        'left_separator_defect_pairing': pairing,
        'left_separator_source3_contraction_pairing': source3_pairing,
        'left_separator_source1_wedge_pairing': source1_pairing,
        'left_separator_kills_all_correction_columns': True,
        'max_abs_highest_tensor_cell': max_tensor,
        'conservative_gaussian_integer_double_bound': conservative_bound,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE3, SOURCE3_MANIFEST, HOMOGENEOUS,
                          HOMOGENEOUS_MANIFEST, SOURCE1, RADICAL,
                          TARGET, FACTOR, FIRST, SPLIT, RULE, physical.JOIN,
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'First-order radical-degree-two highest-factor affine screen. It includes the degree-zero null-kernel shift, the degree-one correction it induces, and both homogeneous degree-three scalar shifts. This over-approximates the admissible shifts because their degree-four special-fibre continuation is not enforced. A rank obstruction here excludes first-order lift of the specified degree-two leading line in this fixed coupled operator and frame; it does not exclude other null solutions or parent constructions.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [base_rank, shift_rank, full_shift_rank, joined_rank],
                      'separator_support': sum(bool(x) for x in separator),
                      'separator_pairing': pairing,
                      'denominator': common}))


if __name__ == '__main__':
    main()
