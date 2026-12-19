#!/usr/bin/env python3
"""Physical-frame active hook429 map on the degree-one spinor-highest block."""

import hashlib
import json
import math
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical
from p06_selector_n1_128_right128_total768_highest import exact_kernel


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k1_spinor_highest_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
ACTIVE = OLD / 'coupled_vector_320_active_derivative_128_to_even_v1.json'
FK = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
OUT = BASE / 'hook429_k1_active_factor_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(raw):
    return np.asarray(raw)[..., 0] + 1j * np.asarray(raw)[..., 1]


def derivative_matrix():
    active = np.zeros((16, 128, 128), dtype=np.complex128)
    data = json.loads(ACTIVE.read_text())
    assert data['passed']
    for generator, source, target, real, imag in data['entries']:
        active[generator, source, target] += complex(real, imag)
    rotor = gaussian(np.frombuffer(FK.read_bytes(), dtype='<i8', count=2048,
                                   offset=176).reshape(32, 32, 2))
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    raw_s = gaussian(np.array(struct.unpack_from('<2048i', physical.PHYS.read_bytes(), 8))
                     .reshape(32, 32, 2))
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ raw_s
    return np.einsum('ab,jb,jir->air', s, inverse2[16:, :], active,
                     optimize=True)


def physical_source_map():
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    inverse = gaussian(np.array(struct.unpack_from('<2048q',
        physical.JOIN.read_bytes(), 176)).reshape(32, 32, 2))
    mapping = np.zeros((9, 16, 144), dtype=np.complex128)
    for v in range(9):
        for a in range(16):
            for j, vector_value in physical.vector_numerators(v):
                for beta in range(16):
                    mapping[v, a, j * 16 + beta] += (
                        vector_value * phase[a] * inverse[16 + beta, a])
    reps = np.array(struct.unpack_from('<149248i', physical.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    reconstruct = np.array([reps[231 + (j + 2) * 32 + (a + 16), 128:256]
                            for j in range(9) for a in range(16)])
    assert np.array_equal(reconstruct[:128], np.eye(128, dtype=np.int64))
    return mapping, reconstruct


def selected_rows(target_matrix, prime):
    phase = pow(3, (prime - 1) // 4, prime)
    assert phase * phase % prime == prime - 1
    basis = {}
    selected = []
    for row in np.flatnonzero(np.any(target_matrix, axis=1)):
        vector = np.array([(int(z.real) + phase * int(z.imag)) % prime
                           for z in target_matrix[row]], dtype=np.int64)
        for lead, pivot in sorted(basis.items()):
            if vector[lead]:
                vector = (vector - vector[lead] * pivot) % prime
        if not np.any(vector):
            continue
        lead = int(np.flatnonzero(vector)[0])
        basis[lead] = vector * pow(int(vector[lead]), -1, prime) % prime
        selected.append(int(row))
        if len(selected) == target_matrix.shape[1]:
            break
    assert len(selected) == target_matrix.shape[1]
    return selected


def main():
    highest = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    assert highest['passed'] and target['passed']
    assert highest['basis_dimension'] == 9
    block = next(x for x in target['target']
                 if x['weight_doubled'] == [1, 1, 1, 1])
    assert len(block['lines']) == 8
    target_matrix = np.zeros((11 * 32 * 128, 8), dtype=np.complex128)
    for column, line in enumerate(block['lines']):
        for axis, alpha, physical_even, real, imag in line['records']:
            target_matrix[(axis * 32 + alpha) * 128 + physical_even, column] += (
                complex(real, imag))
    mapping, reconstruct = physical_source_map()
    gamma_flat = np.array(struct.unpack_from('<11264b',
        physical.PHYS.read_bytes(), 16392), dtype=np.int64).reshape(11, 32, 32)
    hp = gamma_flat[2:11, 16:, 16:]
    derivative = derivative_matrix()
    _, c, gamma, metric, dual = operator.frame()
    for i in range(11):
        for j in range(11):
            left = sum(metric[k] * dict(source_frame.choices(i)).get(k, 0) *
                       dict(source_frame.choices(j)).get(k, 0) for k in range(11))
            expected = 4 if i == j == 4 else 2 if (
                i < 9 and j < 9 and i + j == 8 or (i, j) in ((9, 10), (10, 9))) else 0
            assert left == expected
    projected_cache = {}
    def projected(h, b, d):
        key = (h, b, d)
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            projected_cache[key] = [(axis, alpha, beta, value)
                                    for axis, matrix in enumerate(matrices)
                                    for alpha, beta in zip(*np.nonzero(matrix))
                                    if (value := matrix[alpha, beta])]
        return projected_cache[key]
    outputs = np.zeros((target_matrix.shape[0], 9), dtype=np.complex128)
    group_counts = []
    physical_trace_checks = 0
    reconstruction_cells = 0
    for column, line in enumerate(highest['basis']):
        groups = defaultdict(lambda: np.zeros(144, dtype=np.complex128))
        for (h, b, d, v, a), coefficient in line:
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    groups[(orth_h, orth_b, orth_d)] += (
                        coefficient * h_value * form_value * mapping[v, a])
        groups = {key: value for key, value in groups.items() if np.any(value)}
        group_counts.append(len(groups))
        out = outputs[:, column].reshape(11, 32, 128)
        for (h, b, d), full in groups.items():
            free = full[:128]
            assert np.array_equal(reconstruct @ free, full)
            reconstruction_cells += 144
            for alpha in range(16):
                assert sum(hp[j, alpha, beta] * full[j * 16 + beta]
                           for j in range(9) for beta in range(16)) == 0
                physical_trace_checks += 1
            effective = np.einsum('s,bsr->br', free, derivative, optimize=True)
            for axis, alpha, beta, value in projected(h, b, d):
                out[axis, alpha, :] += value * effective[beta, :]
    assert np.array_equal(outputs, np.rint(outputs.real) + 1j * np.rint(outputs.imag))
    rows = selected_rows(target_matrix, 65537)
    solution = np.linalg.solve(target_matrix[rows], outputs[rows])
    rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20),
                  Fraction(float(z.imag)).limit_denominator(1 << 20))
                 for z in row] for row in solution]
    denominator = 1
    for row in rational:
        for real, imag in row:
            denominator = math.lcm(denominator, real.denominator, imag.denominator)
    numerator = np.array([[complex(int(real * denominator),
                                   int(imag * denominator))
                           for real, imag in row] for row in rational])
    max_output = max(np.max(np.abs(outputs.real)), np.max(np.abs(outputs.imag)))
    max_target = max(np.max(np.abs(target_matrix.real)),
                     np.max(np.abs(target_matrix.imag)))
    max_numerator = max(np.max(np.abs(numerator.real)),
                        np.max(np.abs(numerator.imag)))
    assert max(denominator * max_output, 16 * max_target * max_numerator) < 2**53
    residual = denominator * outputs - target_matrix @ numerator
    assert not np.any(residual)
    assert not np.any(numerator.real)
    rows_for_rank = {i: {j: int(z.imag) for j, z in enumerate(row) if z.imag}
                     for i, row in enumerate(numerator)}
    rank, kernel = exact_kernel(rows_for_rank, 9)
    assert rank == 7 and [sum(z != 0 for z in x) for x in kernel] == [1, 1]
    report = {
        'schema': 'hook429_k1_active_factor_v1',
        'passed': True,
        'weight_doubled': [1, 1, 1, 1],
        'source_columns': 9,
        'target_rows': 8,
        'full_tensor_rows': int(target_matrix.shape[0]),
        'physical_hook_group_counts': group_counts,
        'physical128_reconstruction_cells_checked': reconstruction_cells,
        'physical_gamma_trace_checks': physical_trace_checks,
        'operator_tensor_groups_cached': len(projected_cache),
        'coefficient_denominator': denominator,
        'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                   for row in numerator],
        'exact_coefficient_rank': rank,
        'exact_kernel_support_sizes': [sum(z != 0 for z in x) for x in kernel],
        'exact_kernel_free_columns': [x.index(1) for x in kernel],
        'float_integer_exactness_bound': int(max(denominator * max_output,
                                                  16 * max_target * max_numerator)),
        'full_tensor_residual_nonzero_cells': int(np.count_nonzero(residual)),
        'boundary': 'Special-null active-factor highest map for k1 only. Radical wedge and first-s contraction, full scalar join, regular kernel and physical readout remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, ACTIVE, FK, physical.PHYS,
                          physical.JOIN, physical.REPS, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts, 'denominator': denominator,
                      'nonzero_coefficients': int(np.count_nonzero(numerator))}))


if __name__ == '__main__':
    main()
