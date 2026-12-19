#!/usr/bin/env python3
"""Complete degree-one to degree-two hook429 scalar wedge block."""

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
from certify_hook429_k1_active_factor_v1 import physical_source_map, selected_rows


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k1_scalar_basis_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k2_v1.json'
TARGET = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
OUT = BASE / 'hook429_k1_k2_wedge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    radial = json.loads(RADICAL.read_text())
    target = json.loads(TARGET.read_text())
    assert source['passed'] and radial['passed'] and target['passed']
    assert source['basis_dimension'] == 9
    functional = [{tuple(sorted(15 - a for a in indices)): -value
                   for indices, value in block['basis_support']}
                  for block in radial['irreps']]
    assert functional == [{(12, 15): 1, (13, 14): -1}, {(14, 15): -1}]
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    mapping, reconstruct = physical_source_map()
    _, c, gamma, metric, dual = operator.frame()
    transitions = {}
    for radical in range(16):
        candidates = []
        for beta in range(16):
            new = 15 - beta
            if new == radical:
                continue
            pair = tuple(sorted((radical, new)))
            orientation = -1 if new > radical else 1
            for block, ell in enumerate(functional):
                if pair in ell:
                    candidates.append((block, beta,
                                       -phase[beta] * orientation * ell[pair]))
        transitions[radical] = candidates
    basis_matrices = []
    for weight in ([2, 2, 0, 0], [2, 2, 2, 0]):
        target_block = next(x for x in target['target']
                            if x['weight_doubled'] == weight)
        matrix = np.zeros((11 * 32 * 128, len(target_block['lines'])),
                          dtype=np.complex128)
        for column, line in enumerate(target_block['lines']):
            for axis, alpha, physical_index, real, imag in line['records']:
                matrix[(axis * 32 + alpha) * 128 + physical_index, column] += (
                    complex(real, imag))
        assert matrix.shape[1] == 8
        basis_matrices.append(matrix)
    projected_cache = {}
    def projected_column(h, b, d, beta):
        key = (h, b, d, beta)
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            projected_cache[key] = [(axis, alpha, value)
                                    for axis, matrix in enumerate(matrices)
                                    for alpha in range(32)
                                    if (value := matrix[alpha, beta])]
        return projected_cache[key]
    outputs = [np.zeros((basis_matrices[0].shape[0], 9), dtype=np.complex128)
               for _ in range(2)]
    group_counts = []
    reconstruction_cells = 0
    for column, line in enumerate(source['basis']):
        groups = defaultdict(lambda: np.zeros(144, dtype=np.complex128))
        for (h, b, d, v, a, radical), value in line:
            if not transitions[radical]:
                continue
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    groups[(orth_h, orth_b, orth_d, radical)] += (
                        value * h_value * form_value * phase[radical] * mapping[v, a])
        groups = {key: vector for key, vector in groups.items() if np.any(vector)}
        group_counts.append(len(groups))
        for (h, b, d, radical), full in groups.items():
            free = full[:128]
            assert np.array_equal(reconstruct @ free, full)
            reconstruction_cells += 144
            for block, beta, scalar in transitions[radical]:
                out = outputs[block][:, column].reshape(11, 32, 128)
                for axis, alpha, value in projected_column(h, b, d, beta):
                    out[axis, alpha, :] += scalar * value * free
    blocks = []
    for weight, matrix, output in zip(([2, 2, 0, 0], [2, 2, 2, 0]),
                                      basis_matrices, outputs):
        assert np.array_equal(output, np.rint(output.real) + 1j * np.rint(output.imag))
        rows = selected_rows(matrix, 65537)
        numeric = np.linalg.solve(matrix[rows], output[rows])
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
        bound = max(denominator * max(np.max(np.abs(output.real)),
                                      np.max(np.abs(output.imag))),
                    16 * max(np.max(np.abs(matrix.real)),
                             np.max(np.abs(matrix.imag))) *
                    max(np.max(np.abs(numerator.real)),
                        np.max(np.abs(numerator.imag))))
        assert bound < 2**53
        residual = denominator * output - matrix @ numerator
        assert not np.any(residual)
        blocks.append({'target_weight_doubled': weight,
                       'source_columns': 9, 'target_rows': 8,
                       'coefficient_denominator': denominator,
                       'coefficient_numerators': [[[int(z.real), int(z.imag)]
                                                  for z in row] for row in numerator],
                       'full_tensor_residual_nonzero_cells':
                       int(np.count_nonzero(residual)),
                       'float_integer_exactness_bound': int(bound)})
    report = {
        'schema': 'hook429_k1_k2_wedge_v1', 'passed': True,
        'shape': [16, 9], 'blocks': blocks,
        'source_tensor_groups': group_counts,
        'physical128_reconstruction_cells_checked': reconstruction_cells,
        'projected_operator_columns_cached': len(projected_cache),
        'boundary': 'Complete k1-to-k2 wedge block in pinned radical highest normalization. Other neighboring bands, explicit mixed relation and physical readout remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, RADICAL, TARGET,
                          Path(physical_source_map.__code__.co_filename).resolve(),
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts,
                      'denominators': [x['coefficient_denominator'] for x in blocks],
                      'nonzero_coefficients': [sum(z != [0, 0] for row in x[
                          'coefficient_numerators'] for z in row) for x in blocks]}))


if __name__ == '__main__':
    main()
