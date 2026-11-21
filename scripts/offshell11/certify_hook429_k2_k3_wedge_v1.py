#!/usr/bin/env python3
"""Full-tensor radical wedge from degree-two hook scalar sources."""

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
NORMALIZATION = BASE / 'hook429_k2_scalar_normalization_v1.json'
TARGET = OLD / 'coupled_vector_320_odd_factor_degree3_physical_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k3_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
OUT = BASE / 'hook429_k2_k3_wedge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    normal = json.loads(NORMALIZATION.read_text())
    target = json.loads(TARGET.read_text())
    radical = json.loads(RADICAL.read_text())
    frame = json.loads(FRAME.read_text())
    assert all(data['passed'] for data in (source, normal, target, radical, frame))
    assert len(source['lines']) == len(normal['primitive_to_unit_highest']) == 16
    scales = [Fraction(*pair) for pair in normal['primitive_to_unit_highest']]
    functionals = [{tuple(sorted(15 - a for a in axes)): -value
                    for axes, value in block['basis_support']}
                   for block in radical['irreps']]
    relevant = set().union(*(set(f) for f in functionals))
    assert len(functionals) == len(target['target']) == 2
    basis = []
    rows = []
    for block in target['target']:
        matrix = np.zeros((11 * 32 * 128, len(block['lines'])), dtype=np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical, real, imag in line['records']:
                matrix[(axis * 32 + alpha) * 128 + physical, col] += complex(real, imag)
        basis.append(matrix)
        rows.append(selected_rows(matrix, 65537))
    even_options = physical_even_options(frame)
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    _, c, gamma, metric, dual = operator.frame()
    projected_cache = {}

    def projected(h, b, d, beta):
        key = h, b, d, beta
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = c @ gamma[b] @ gamma[d]
            matrices, _ = operator.jet.project(raw, dual, metric)
            projected_cache[key] = [(axis, alpha, value)
                                    for axis, matrix in enumerate(matrices)
                                    for alpha in range(32)
                                    if (value := matrix[alpha, beta])]
        return projected_cache[key]

    outputs = [np.zeros((11 * 32 * 128, 16), dtype=np.complex128) for _ in range(2)]
    group_counts = []
    filtered_records = []
    for col, line in enumerate(source['lines']):
        groups = defaultdict(lambda: np.zeros(128, dtype=np.complex128))
        count = 0
        for raw_hook, kind, raw_axes, raw_rad, value in line['records']:
            rad = tuple(raw_rad)
            if not any(tuple(sorted((*rad, 15 - beta))) in relevant
                       for beta in range(16) if 15 - beta not in rad):
                continue
            count += 1
            coefficient = value * phase[rad[0]] * phase[rad[1]]
            h, b, d = raw_hook
            for orth_h, h_value in source_frame.choices(h):
                for (orth_b, orth_d), form_value in source_frame.exterior_numerators(
                        'form', (b, d)).items():
                    vector = groups[(orth_h, orth_b, orth_d, rad)]
                    for physical, physical_value in even_options(kind, tuple(raw_axes)):
                        vector[physical] += (
                            coefficient * h_value * form_value * physical_value)
        groups = {key: vector for key, vector in groups.items() if np.any(vector)}
        group_counts.append(len(groups))
        filtered_records.append(count)
        out = [matrix[:, col].reshape(11, 32, 128) for matrix in outputs]
        for (h, b, d, rad), vector in groups.items():
            for beta in range(16):
                new = 15 - beta
                if new in rad:
                    continue
                triple = tuple(sorted((*rad, new)))
                if triple not in relevant:
                    continue
                sign = -1 if sum(new > old for old in rad) & 1 else 1
                for channel, functional in enumerate(functionals):
                    if triple not in functional:
                        continue
                    coefficient = -phase[beta] * sign * functional[triple]
                    for axis, alpha, value in projected(h, b, d, beta):
                        out[channel][axis, alpha] += coefficient * value * vector
    reports = []
    for channel, (matrix, row_indices, output) in enumerate(zip(basis, rows, outputs)):
        assert np.array_equal(output, np.rint(output.real) + 1j * np.rint(output.imag))
        numeric = np.linalg.solve(matrix[row_indices], output[row_indices])
        rational = [[(Fraction(float(z.real)).limit_denominator(1 << 20) / scales[col],
                      Fraction(float(z.imag)).limit_denominator(1 << 20) / scales[col])
                     for col, z in enumerate(row)] for row in numeric]
        denominator = math.lcm(*(part.denominator for row in rational
                                 for pair in row for part in pair))
        numerators = np.asarray([[complex(int(real * denominator),
                                         int(imag * denominator))
                                  for real, imag in row] for row in rational])
        exact_scale = math.lcm(*(z.denominator for z in scales))
        output_normalized = output / np.asarray(scales, dtype=np.complex128)[None, :]
        bound = max(denominator * max(np.max(np.abs(output_normalized.real)),
                                      np.max(np.abs(output_normalized.imag))),
                    16 * max(np.max(np.abs(matrix.real)), np.max(np.abs(matrix.imag))) *
                    max(np.max(np.abs(numerators.real)),
                        np.max(np.abs(numerators.imag))))
        assert bound < 2**53
        residual = denominator * output_normalized - matrix @ numerators
        assert not np.any(residual)
        assert not np.any(numerators.imag)
        reports.append({'weight_doubled': target['target'][channel]['weight_doubled'],
                        'target_rows': matrix.shape[1],
                        'coefficient_denominator': denominator,
                        'coefficient_numerators': [[[int(z.real), int(z.imag)]
                                                   for z in row] for row in numerators],
                        'full_tensor_residual_nonzero_cells': 0,
                        'float_integer_exactness_bound': int(bound)})
    report = {
        'schema': 'hook429_k2_k3_wedge_v1', 'passed': True,
        'shape': [24, 16], 'source_filtered_record_counts': filtered_records,
        'source_tensor_group_counts': group_counts, 'blocks': reports,
        'operator_tensor_groups_cached': len(projected_cache),
        'boundary': 'Complete null radical wedge k2-to-k3 in the unit-highest hook scalar basis, checked against every physical target tensor component. Higher bands, full mixed regular kernel and physical readout remain separate.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, NORMALIZATION, TARGET, RADICAL, FRAME,
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__),
                          Path(physical_even_options.__code__.co_filename).resolve(),
                          Path(selected_rows.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'groups': group_counts,
                      'denominators': [x['coefficient_denominator'] for x in reports]}))


if __name__ == '__main__':
    main()
