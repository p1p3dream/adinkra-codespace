#!/usr/bin/env python3
"""Complete degree-zero to degree-one hook429 scalar wedge block."""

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
from certify_hook429_k0_physical_operator_v1 import gaussian, physical44_options
from certify_hook429_k1_active_factor_v1 import selected_rows


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k0_scalar_basis_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
OUT = BASE / 'hook429_k0_k1_wedge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    frame = json.loads(FRAME.read_text())
    target = json.loads(TARGET.read_text())
    assert source['passed'] and frame['passed'] and target['passed']
    n = gaussian(frame['vector_inverse_numerator'])
    target_block = next(x for x in target['target']
                        if x['weight_doubled'] == [1, 1, 1, 1])
    target_matrix = np.zeros((11 * 32 * 128, 8), dtype=np.complex128)
    for column, line in enumerate(target_block['lines']):
        for axis, alpha, physical_index, real, imag in line['records']:
            target_matrix[(axis * 32 + alpha) * 128 + physical_index, column] += (
                complex(real, imag))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    _, c, gamma, metric, dual = operator.frame()
    cache = {}
    def projected(h, b, d):
        key = (h, b, d)
        if key not in cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            cache[key] = [(axis, matrix[:, 0]) for axis, matrix in enumerate(matrices)
                          if np.any(matrix[:, 0])]
        return cache[key]
    outputs = np.zeros((target_matrix.shape[0], 2), dtype=np.complex128)
    group_counts = []
    for column, line in enumerate(source['basis']):
        groups = defaultdict(lambda: np.zeros(44, dtype=np.complex128))
        for raw_key, numerator, denominator in line:
            h, b, d, k, ell = raw_key
            assert Fraction(18 * numerator, denominator).denominator == 1
            scalar = 18 * numerator // denominator
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    for physical_index, physical_value in physical44_options((k, ell), n):
                        groups[(orth_h, orth_b, orth_d)][physical_index] += (
                            scalar * h_value * form_value * physical_value)
        groups = {key: value for key, value in groups.items() if np.any(value)}
        group_counts.append(len(groups))
        out = outputs[:, column].reshape(11, 32, 128)
        for (h, b, d), vector in groups.items():
            for axis, column0 in projected(h, b, d):
                out[axis, :, :44] += -phase[0] * np.outer(column0, vector)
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
    bound = max(denominator * max(np.max(np.abs(outputs.real)),
                                  np.max(np.abs(outputs.imag))),
                16 * max(np.max(np.abs(target_matrix.real)),
                         np.max(np.abs(target_matrix.imag))) *
                max(np.max(np.abs(numerator.real)),
                    np.max(np.abs(numerator.imag))))
    assert bound < 2**53
    residual = denominator * outputs - target_matrix @ numerator
    assert not np.any(residual)
    report = {
        'schema': 'hook429_k0_k1_wedge_v1', 'passed': True,
        'shape': [8, 2], 'source_scale': 18,
        'source_tensor_groups': group_counts,
        'coefficient_denominator': denominator,
        'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                   for row in numerator],
        'full_tensor_residual_nonzero_cells': int(np.count_nonzero(residual)),
        'float_integer_exactness_bound': int(bound),
        'boundary': 'Complete k0-to-k1 radical wedge block for the fixed hook429 scalar source basis. Other wedge and contraction bands, explicit mixed relation and physical readout remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, FRAME, TARGET, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical44_options.__code__.co_filename).resolve(),
                          Path(selected_rows.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts, 'denominator': denominator,
                      'nonzero_coefficients': int(np.count_nonzero(numerator))}))


if __name__ == '__main__':
    main()
