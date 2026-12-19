#!/usr/bin/env python3
"""Physical active hook429 maps on degree-eight highest blocks."""

import hashlib
import itertools
import json
import math
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical
from p06_selector_n1_128_right128_total768_highest import exact_kernel
from certify_hook429_k1_active_factor_v1 import gaussian, selected_rows


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k8_even_highest_v1.json'
TARGET = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
ACTIVE44 = OLD / 'coupled_vector_320_active_derivative_44_to_128_v1.json'
ACTIVE84 = OLD / 'coupled_vector_320_active_derivative_84_to_128_v1.json'
FK = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
OUT = BASE / 'hook429_k8_active_factor_v1.json'
DEGREE = 8


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def derivative_matrix():
    active = np.zeros((16, 128, 128), dtype=np.complex128)
    for path, offset in ((ACTIVE44, 0), (ACTIVE84, 44)):
        data = json.loads(path.read_text())
        assert data['passed']
        for generator, source, target, real, imag in data['entries']:
            active[generator, offset + source, target] += complex(real, imag)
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


def physical_even_options(frame):
    n = gaussian(frame['vector_inverse_numerator'])
    w = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {triple: i for i, triple in enumerate(triples)}
    pairs = list(itertools.combinations(range(9), 2))
    cache = {}
    def options(kind, axes):
        key = (kind, tuple(axes))
        if key not in cache:
            if kind == '84':
                row = w[triple_index[tuple(axes)]]
                cache[key] = [(44 + j, row[j]) for j in range(84) if row[j]]
            else:
                i, j = axes
                matrix = (2 * np.outer(n[i], n[i]) if i == j else
                          np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
                cache[key] = ([(k, matrix[k, k]) for k in range(8) if matrix[k, k]] +
                              [(8 + k, matrix[a, b]) for k, (a, b) in enumerate(pairs)
                               if matrix[a, b]])
        return cache[key]
    return options


def main():
    highest = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    frame = json.loads(FRAME.read_text())
    assert highest['passed'] and target['passed'] and frame['passed']
    derivative = derivative_matrix()
    even_options = physical_even_options(frame)
    _, c, gamma, metric, dual = operator.frame()
    cache = {}
    def projected(h, b, d):
        key = (h, b, d)
        if key not in cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            cache[key] = [(axis, alpha, beta, value)
                          for axis, matrix in enumerate(matrices)
                          for alpha, beta in zip(*np.nonzero(matrix))
                          if (value := matrix[alpha, beta])]
        return cache[key]
    blocks = []
    for source_block in highest['blocks']:
        target_block = next((x for x in target['target']
                            if x['weight_doubled'] == source_block['weight_doubled']), None)
        source_lines = source_block['basis']
        if target_block is None:
            assert source_block['weight_doubled'] == [8, 0, 0, 0]
            blocks.append({
                'weight_doubled': source_block['weight_doubled'],
                'source_columns': len(source_lines), 'target_rows': 0,
                'source_tensor_groups': [], 'coefficient_denominator': 1,
                'coefficient_numerators': [], 'exact_coefficient_rank': 0,
                'exact_kernel_dimension': len(source_lines),
                'full_tensor_residual_nonzero_cells': 0,
                'float_integer_exactness_bound': 0})
            continue
        target_lines = target_block['lines']
        assert len(target_lines) > 0
        target_matrix = np.zeros((11 * 32 * 128, len(target_lines)),
                                 dtype=np.complex128)
        for column, line in enumerate(target_lines):
            for axis, alpha, physical_index, real, imag in line['records']:
                target_matrix[(axis * 32 + alpha) * 128 + physical_index, column] += (
                    complex(real, imag))
        outputs = np.zeros((target_matrix.shape[0], len(source_lines)),
                           dtype=np.complex128)
        group_counts = []
        for column, line in enumerate(source_lines):
            groups = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
            for (h, b, d), kind, axes, value in line:
                for orth_h, h_value in source_frame.choices(h):
                    for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                            'form', (b, d)).items():
                        for physical_index, physical_value in even_options(kind, axes):
                            groups[(orth_h, orth_b, orth_d)][physical_index] += (
                                value * h_value * form_value * physical_value)
            groups = {key: vector for key, vector in groups.items() if np.any(vector)}
            group_counts.append(len(groups))
            out = outputs[:, column].reshape(11, 32, 128)
            for (h, b, d), vector in groups.items():
                effective = np.einsum('s,bsr->br', vector, derivative, optimize=True)
                for axis, alpha, beta, value in projected(h, b, d):
                    out[axis, alpha, :] += value * effective[beta, :]
        assert np.array_equal(outputs, np.rint(outputs.real) + 1j * np.rint(outputs.imag))
        rows = selected_rows(target_matrix, 65537)
        numeric = np.linalg.solve(target_matrix[rows], outputs[rows])
        rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20),
                      Fraction(float(z.imag)).limit_denominator(1 << 20))
                     for z in row] for row in numeric]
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
        exact_bound = max(denominator * max_output, 16 * max_target * max_numerator)
        assert exact_bound < 2**53
        residual = denominator * outputs - target_matrix @ numerator
        assert not np.any(residual)
        assert not np.any(numerator.real)
        rank, kernel = exact_kernel({i: {j: int(z.imag) for j, z in enumerate(row)
                                        if z.imag} for i, row in enumerate(numerator)},
                                    len(source_lines))
        blocks.append({
            'weight_doubled': source_block['weight_doubled'],
            'source_columns': len(source_lines), 'target_rows': len(target_lines),
            'source_tensor_groups': group_counts,
            'coefficient_denominator': denominator,
            'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                       for row in numerator],
            'exact_coefficient_rank': rank,
            'exact_kernel_dimension': len(kernel),
            'full_tensor_residual_nonzero_cells': int(np.count_nonzero(residual)),
            'float_integer_exactness_bound': int(exact_bound),
        })
    report = {
        'schema': f'hook429_k{DEGREE}_active_factor_v1',
        'passed': True,
        'blocks': blocks,
        'operator_tensor_groups_cached': len(cache),
        'boundary': f'Special-null active-factor highest maps on k{DEGREE} types only. Radical coevaluation and neighboring bands, full scalar join, regular kernel and physical readout remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, FRAME, ACTIVE44, ACTIVE84, FK,
                          physical.PHYS, Path(operator.__file__),
                          Path(source_frame.__file__), Path(bridge.__file__),
                          Path(spinor.__file__), Path(physical.__file__),
                          Path(selected_rows.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [(x['exact_coefficient_rank'], x['source_columns'])
                                for x in blocks],
                      'groups': [x['source_tensor_groups'] for x in blocks]}))


if __name__ == '__main__':
    main()
