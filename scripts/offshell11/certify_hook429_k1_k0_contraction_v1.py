#!/usr/bin/env python3
"""Complete first-s hook429 radical contraction from degree one to zero."""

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
TARGET = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'hook429_k1_k0_contraction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    rule = json.loads(RULE.read_text())
    assert source['passed'] and target['passed'] and rule['passed']
    block = next(x for x in target['target']
                 if x['weight_doubled'] == [0, 0, 0, 0])
    assert len(block['lines']) == 2
    target_matrix = np.zeros((11 * 32 * 128, 2), dtype=np.complex128)
    for column, line in enumerate(block['lines']):
        for axis, alpha, physical_index, real, imag in line['records']:
            target_matrix[(axis * 32 + alpha) * 128 + physical_index, column] += (
                complex(real, imag))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    mapping, reconstruct = physical_source_map()
    _, c, gamma, metric, dual = operator.frame()
    cache = {}
    def projected_column(h, b, d, beta):
        key = (h, b, d, beta)
        if key not in cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            cache[key] = [(axis, alpha, value)
                          for axis, matrix in enumerate(matrices)
                          for alpha in range(32)
                          if (value := matrix[alpha, beta])]
        return cache[key]
    outputs = np.zeros((target_matrix.shape[0], 9), dtype=np.complex128)
    group_counts = []
    for column, line in enumerate(source['basis']):
        groups = defaultdict(lambda: np.zeros(144, dtype=np.complex128))
        for (h, b, d, v, a, radical), value in line:
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    groups[(orth_h, orth_b, orth_d, radical)] += (
                        value * h_value * form_value * phase[radical] * mapping[v, a])
        groups = {key: vector for key, vector in groups.items() if np.any(vector)}
        group_counts.append(len(groups))
        out = outputs[:, column].reshape(11, 32, 128)
        for (h, b, d, radical), full in groups.items():
            free = full[:128]
            assert np.array_equal(reconstruct @ free, full)
            for axis, alpha, value in projected_column(h, b, d, radical):
                out[axis, alpha, :] += value * free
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
                4 * max(np.max(np.abs(target_matrix.real)),
                        np.max(np.abs(target_matrix.imag))) *
                max(np.max(np.abs(numerator.real)),
                    np.max(np.abs(numerator.imag))))
    assert bound < 2**53
    residual = denominator * outputs - target_matrix @ numerator
    assert not np.any(residual)
    report = {
        'schema': 'hook429_k1_k0_contraction_v1', 'passed': True,
        'shape': [2, 9],
        'source_tensor_groups': group_counts,
        'coefficient_denominator': denominator,
        'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                   for row in numerator],
        'full_tensor_residual_nonzero_cells': int(np.count_nonzero(residual)),
        'float_integer_exactness_bound': int(bound),
        'boundary': 'Complete first-s k1-to-k0 radical contraction block. Higher blocks, regular mixed lift, physical readout and off-shell tests remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, RULE,
                          Path(physical_source_map.__code__.co_filename).resolve(),
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts, 'denominator': denominator,
                      'nonzero_coefficients': int(np.count_nonzero(numerator))}))


if __name__ == '__main__':
    main()
