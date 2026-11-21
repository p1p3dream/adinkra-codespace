#!/usr/bin/env python3
"""Full-tensor first-s contraction from the hook degree-two scalar basis."""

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
from certify_hook429_k2_active_factor_v1 import physical_even_options
from certify_hook429_k1_active_factor_v1 import selected_rows


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k2_scalar_basis_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'hook429_k2_k1_contraction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    frame = json.loads(FRAME.read_text())
    rule = json.loads(RULE.read_text())
    assert all(data['passed'] for data in (source, target, frame, rule))
    block = next(x for x in target['target']
                 if x['weight_doubled'] == [1, 1, 1, 1])
    assert len(block['lines']) == 8 and len(source['lines']) == 16
    basis = np.zeros((11 * 32 * 128, 8), dtype=np.complex128)
    for col, line in enumerate(block['lines']):
        for axis, alpha, physical, real, imag in line['records']:
            basis[(axis * 32 + alpha) * 128 + physical, col] += complex(real, imag)
    rows = selected_rows(basis, 65537)
    even_options = physical_even_options(frame)
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    _, c, gamma, metric, dual = operator.frame()
    projected_cache = {}

    def projected(h, b, d, radical):
        key = h, b, d, radical
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            projected_cache[key] = [(axis, alpha, value)
                                    for axis, matrix in enumerate(matrices)
                                    for alpha in range(32)
                                    if (value := matrix[alpha, radical])]
        return projected_cache[key]

    outputs = np.zeros((11 * 32 * 128, 16), dtype=np.complex128)
    group_counts = []
    filtered_records = []
    for col, line in enumerate(source['lines']):
        groups = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
        count = 0
        for raw_hook, kind, raw_axes, raw_rad, value in line['records']:
            rad = tuple(raw_rad)
            if 15 not in rad:
                continue
            count += 1
            residual = rad[0] if rad[1] == 15 else rad[1]
            sign = -1 if rad.index(residual) & 1 else 1
            coefficient = value * phase[rad[0]] * phase[rad[1]] * sign
            h, b, d = raw_hook
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    vector = groups[(orth_h, orth_b, orth_d, residual)]
                    for physical, physical_value in even_options(kind, tuple(raw_axes)):
                        vector[physical] += (
                            coefficient * h_value * form_value * physical_value)
        groups = {key: vector for key, vector in groups.items() if np.any(vector)}
        group_counts.append(len(groups))
        filtered_records.append(count)
        output = outputs[:, col].reshape(11, 32, 128)
        for (h, b, d, radical), vector in groups.items():
            for axis, alpha, value in projected(h, b, d, radical):
                output[axis, alpha] += value * vector
    assert np.array_equal(outputs, np.rint(outputs.real) + 1j * np.rint(outputs.imag))
    numeric = np.linalg.solve(basis[rows], outputs[rows])
    rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20),
                  Fraction(float(z.imag)).limit_denominator(1 << 20))
                 for z in row] for row in numeric]
    denominator = math.lcm(*(part.denominator
                             for row in rational for pair in row for part in pair))
    numerators = np.asarray([[complex(int(real * denominator),
                                     int(imag * denominator))
                              for real, imag in row] for row in rational])
    bound = max(denominator * max(np.max(np.abs(outputs.real)),
                                  np.max(np.abs(outputs.imag))),
                8 * max(np.max(np.abs(basis.real)), np.max(np.abs(basis.imag))) *
                max(np.max(np.abs(numerators.real)), np.max(np.abs(numerators.imag))))
    assert bound < 2**53
    residual = denominator * outputs - basis @ numerators
    assert not np.any(residual)
    assert not np.any(numerators.imag)
    report = {
        'schema': 'hook429_k2_k1_contraction_v1', 'passed': True,
        'shape': [8, 16], 'source_filtered_record_counts': filtered_records,
        'source_tensor_group_counts': group_counts,
        'coefficient_denominator': denominator,
        'coefficient_numerators': [[[int(z.real), int(z.imag)] for z in row]
                                   for row in numerators],
        'operator_tensor_groups_cached': len(projected_cache),
        'float_integer_exactness_bound': int(bound),
        'full_tensor_residual_nonzero_cells': 0,
        'boundary': 'Complete first-s k2-to-k1 contraction block in the primitive hook scalar basis. The k2 active diagonal normalization and k2-to-k3 wedge remain separate; no mixed regular relation or physical image is inferred.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, FRAME, RULE, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical_even_options.__code__.co_filename).resolve(),
                          Path(selected_rows.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts, 'denominator': denominator}))


if __name__ == '__main__':
    main()
