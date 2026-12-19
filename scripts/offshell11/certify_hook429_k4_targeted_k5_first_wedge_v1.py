#!/usr/bin/env python3
"""Exact first Spin9 channel of k4-to-k5 hook wedge for six lift columns."""

import collections
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k1_active_factor_v1 import selected_rows
from certify_hook429_k2_active_factor_v1 import physical_even_options

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k4_targeted_scalar_basis_v1.json'
SCALES = BASE / 'hook429_k4_targeted_k3_contraction_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k5_v1.json'
TARGET = OLD / 'coupled_vector_320_full_odd_factor_physical_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'hook429_k4_targeted_k5_first_wedge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (SOURCE, SCALES, RADICAL, TARGET, FRAME, RULE)
    source_report, scales_report, radical, target, frame, rule = [
        json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in
               (source_report, scales_report, radical, target, frame, rule))
    payload_path = ROOT / source_report['payload_path']
    assert sha(payload_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(payload_path.read_bytes()))['lines']
    assert [line['hook_k4_local_column'] for line in source] == [5, 10, 12, 22, 24, 28]
    high = radical['irreps'][0]
    assert high['highest_weight'] == [3, 1, 1, 1]
    functional = {tuple(sorted(15 - a for a in axes)): value
                  for axes, value in high['basis_support']}
    relevant = {tuple(axis for i, axis in enumerate(quint) if i != position)
                for quint in functional for position in range(5)}
    even_options = physical_even_options(frame)
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    _, charge, gamma, metric, dual = operator.frame()
    block = next(item for item in target['target']
                 if item['weight_doubled'] == [3, 1, 1, 1])
    basis = np.zeros((11 * 32 * 128, len(block['lines'])), dtype=np.complex128)
    for col, line in enumerate(block['lines']):
        for axis, alpha, physical_index, real, imaginary in line['records']:
            basis[(axis * 32 + alpha) * 128 + physical_index, col] += (
                complex(real, imaginary))
    assert basis.shape[1] == 14
    rows = selected_rows(basis, 65537)
    projected_cache = {}
    exterior_cache = {}

    def projected(h, b, d):
        key = h, b, d
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = charge @ gamma[b] @ gamma[d]
            projected_cache[key], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[key]

    columns = []
    maximum = 0
    for line in source:
        local = line['hook_k4_local_column']
        groups = collections.defaultdict(
            lambda: np.zeros(128, dtype=np.complex128))
        filtered = 0
        for raw_hook, kind, raw_axes, raw_rad, value in line[
                'primitive_coefficients']:
            rad = tuple(raw_rad)
            if rad not in relevant:
                continue
            filtered += 1
            h, b, d = raw_hook
            key = h, b, d
            if key not in exterior_cache:
                exterior_cache[key] = [
                    (orth_h, orth_b, orth_d, h_value * form_value)
                    for orth_h, h_value in source_frame.choices(h)
                    for (orth_b, orth_d), form_value in
                    source_frame.exterior_numerators('form', (b, d)).items()]
            radical_phase = math.prod(phase[a] for a in rad)
            options = even_options(kind, tuple(raw_axes))
            for orth_h, orth_b, orth_d, exterior_value in exterior_cache[key]:
                vector = groups[(orth_h, orth_b, orth_d, rad)]
                for physical_index, physical_value in options:
                    vector[physical_index] += (
                        value * radical_phase * exterior_value * physical_value)
        output = np.zeros((11, 32, 128), dtype=np.complex128)
        for (h, b, d, rad), vector in groups.items():
            if not np.any(vector):
                continue
            for beta in range(16):
                new = 15 - beta
                if new in rad:
                    continue
                quint = tuple(sorted((*rad, new)))
                factor = functional.get(quint)
                if factor is None:
                    continue
                sign = (-1) ** sum(new > old for old in rad)
                scalar = -phase[beta] * sign * factor
                for axis, matrix in enumerate(projected(h, b, d)):
                    if np.any(matrix[:, beta]):
                        output[axis] += scalar * np.outer(matrix[:, beta], vector)
        flat = output.reshape(-1)
        maximum = max(maximum, int(max(np.max(np.abs(flat.real)),
                                     np.max(np.abs(flat.imag)))))
        numeric = np.linalg.solve(basis[rows], flat[rows])
        rational = [(Fraction(float(z.real)).limit_denominator(1 << 20),
                     Fraction(float(z.imag)).limit_denominator(1 << 20))
                    for z in numeric]
        denominator = math.lcm(*(part.denominator for pair in rational
                                 for part in pair))
        numerator = np.array([complex(int(real * denominator),
                                      int(imaginary * denominator))
                              for real, imaginary in rational])
        bound = max(denominator * max(np.max(np.abs(flat.real)),
                                      np.max(np.abs(flat.imag))),
                    basis.shape[1] * max(np.max(np.abs(basis.real)),
                                          np.max(np.abs(basis.imag))) *
                    max(np.max(np.abs(numerator.real)),
                        np.max(np.abs(numerator.imag))))
        assert bound < 2**53
        assert np.array_equal(basis @ numerator, denominator * flat)
        assert not np.any(numerator.imag)
        columns.append({'hook_k4_local_column': local,
                        'source_records_filtered': filtered,
                        'numerator': [int(z.real) for z in numerator],
                        'denominator': denominator,
                        'full_tensor_support': int(np.count_nonzero(flat))})
        print('k4 hook', local, 'first k5 wedge complete', flush=True)
    scales = {local: Fraction(a, b) for local, a, b in
              scales_report['primitive_to_unit_highest']}
    assert set(scales) == {row['hook_k4_local_column'] for row in columns}
    report = {
        'schema': 'hook429_k4_targeted_k5_first_wedge_v1',
        'passed': True,
        'shape': [14, 6],
        'columns': columns,
        'primitive_to_unit_highest': [
            [local, scales[local].numerator, scales[local].denominator]
            for local in sorted(scales)],
        'complete_first_channel_full_tensor_residuals_zero': True,
        'max_abs_output_cell': maximum,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (*paths, payload_path, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical_even_options.__code__.co_filename).resolve(),
                          Path(__file__))},
        'boundary': 'Complete physical-tensor k4-to-k5 wedge only in the first 14-row Spin9 channel for the six hook columns of the displayed correction. The other 24 degree-five rows, alternative degree-four corrections, full regular lift, scalar image, source membership and gauge remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'max_abs_output_cell': maximum}))


if __name__ == '__main__':
    main()
