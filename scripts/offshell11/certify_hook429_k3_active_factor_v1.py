#!/usr/bin/env python3
"""Physical active hook429 maps on degree-three odd highest blocks."""

import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical
from p06_selector_n1_128_right128_total768_highest import exact_kernel
from certify_hook429_k1_active_factor_v1 import (
    derivative_matrix, physical_source_map, selected_rows)


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k3_odd_highest_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
OUT = BASE / 'hook429_k3_active_factor_v1.json'
DEGREE = 3


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    assert highest['passed'] and target['passed']
    mapping, reconstruct = physical_source_map()
    derivative = derivative_matrix()
    _, c, gamma, metric, dual = operator.frame()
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
    blocks = []
    for source_block in highest['blocks']:
        target_block = next(x for x in target['target']
                            if x['weight_doubled'] == source_block['weight_doubled'])
        source_lines = source_block['basis']
        target_lines = target_block['lines']
        target_matrix = np.zeros((11 * 32 * 128, len(target_lines)),
                                 dtype=np.complex128)
        for column, line in enumerate(target_lines):
            for axis, alpha, physical_index, real, imag in line['records']:
                target_matrix[(axis * 32 + alpha) * 128 + physical_index, column] += (
                    complex(real, imag))
        outputs = np.zeros((target_matrix.shape[0], len(source_lines)),
                           dtype=np.complex128)
        group_counts = []
        reconstruction_cells = 0
        for column, line in enumerate(source_lines):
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
                effective = np.einsum('s,bsr->br', free, derivative, optimize=True)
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
        bound = max(denominator * max_output,
                    2 * len(target_lines) * max_target * max_numerator)
        assert bound < 2**53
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
            'physical128_reconstruction_cells_checked': reconstruction_cells,
            'coefficient_denominator': denominator,
            'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                       for row in numerator],
            'exact_coefficient_rank': rank,
            'exact_kernel_dimension': len(kernel),
            'full_tensor_residual_nonzero_cells': int(np.count_nonzero(residual)),
            'float_integer_exactness_bound': int(bound),
        })
    report = {
        'schema': f'hook429_k{DEGREE}_active_factor_v1', 'passed': True,
        'blocks': blocks,
        'operator_tensor_groups_cached': len(projected_cache),
        'boundary': f'Special-null active-factor highest maps on k{DEGREE} types only. Radical coevaluation, neighboring bands, full scalar join, regular kernel and physical readout remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, physical.PHYS, physical.JOIN,
                          physical.REPS, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical.__file__),
                          Path(derivative_matrix.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [(x['exact_coefficient_rank'], x['source_columns'])
                                for x in blocks],
                      'groups': [x['source_tensor_groups'] for x in blocks]}))


if __name__ == '__main__':
    main()
