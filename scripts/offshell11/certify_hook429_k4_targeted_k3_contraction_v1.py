#!/usr/bin/env python3
"""Exact full-tensor k4-to-k3 contraction for six hook lift columns."""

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
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k1_active_factor_v1 import selected_rows
from certify_hook429_k2_active_factor_v1 import physical_even_options

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k4_targeted_scalar_basis_v1.json'
HIGHEST = BASE / 'hook429_k4_even_highest_v1.json'
RADICAL_SOURCE = OLD / 'coupled_vector_320_radical_highest_k4_v1.json'
RADICAL_TARGET = OLD / 'coupled_vector_320_radical_highest_k3_v1.json'
TARGET = OLD / 'coupled_vector_320_odd_factor_degree3_physical_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
RULE = OLD / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OUT = BASE / 'hook429_k4_targeted_k3_contraction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (SOURCE, HIGHEST, RADICAL_SOURCE, RADICAL_TARGET, TARGET, FRAME, RULE)
    source_report, highest, radial_source, radial_target, target, frame, rule = [
        json.loads(path.read_text()) for path in paths]
    assert all(data['passed'] for data in
               (source_report, highest, radial_source, radial_target, target, frame, rule))
    payload_path = ROOT / source_report['payload_path']
    assert sha(payload_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(payload_path.read_bytes()))['lines']
    assert [line['hook_k4_local_column'] for line in source] == [5, 10, 12, 22, 24, 28]
    offsets = [0, 7, 14, 24, 29, 32]
    scales = {}
    for line in source:
        local = line['hook_k4_local_column']
        block = next(i for i in range(5) if offsets[i] <= local < offsets[i + 1])
        functional = {tuple(sorted(15 - a for a in axes)): value
                      for axes, value in radial_source['irreps'][block]['basis_support']}
        actual = collections.defaultdict(int)
        for hook, kind, axes, rad, value in line['primitive_coefficients']:
            actual[(tuple(hook), kind, tuple(axes))] += (
                value * functional.get(tuple(rad), 0))
        actual = {key: value for key, value in actual.items() if value}
        expected = {(tuple(hook), kind, tuple(axes)): value
                    for hook, kind, axes, value in
                    highest['blocks'][block]['basis'][local - offsets[block]]}
        assert set(actual) == set(expected)
        ratios = {Fraction(actual[key], expected[key]) for key in expected}
        assert len(ratios) == 1
        scales[local] = ratios.pop()
    assert scales == {5: 60, 10: 168, 12: 168,
                      22: -48, 24: 24, 28: 120}
    functionals = [{tuple(sorted(15 - a for a in axes)): -value
                    for axes, value in block['basis_support']}
                   for block in radial_target['irreps']]
    relevant = {tuple(sorted((*triple, beta)))
                for functional in functionals for triple in functional
                for beta in range(16) if beta not in triple}
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    even_options = physical_even_options(frame)
    _, charge, gamma, metric, dual = operator.frame()
    projected_cache = {}
    exterior_cache = {}

    def projected(h, b, d):
        key = h, b, d
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128) for _ in range(11)]
            raw[h] = charge @ gamma[b] @ gamma[d]
            projected_cache[key], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[key]

    bases = []
    selected = []
    for block in target['target']:
        basis = np.zeros((11 * 32 * 128, len(block['lines'])),
                         dtype=np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical_index, real, imaginary in line['records']:
                basis[(axis * 32 + alpha) * 128 + physical_index, col] += (
                    complex(real, imaginary))
        bases.append(basis)
        selected.append(selected_rows(basis, 65537))
    assert [basis.shape[1] for basis in bases] == [14, 10]
    columns = []
    maximum = 0
    for line in source:
        local = line['hook_k4_local_column']
        groups = [collections.defaultdict(
            lambda: np.zeros(128, dtype=np.complex128)) for _ in functionals]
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
            for position, beta in enumerate(rad):
                triple = tuple(a for i, a in enumerate(rad) if i != position)
                for block, functional in enumerate(functionals):
                    factor = functional.get(triple)
                    if factor is None:
                        continue
                    scalar = value * radical_phase * (-1) ** position * factor
                    for orth_h, orth_b, orth_d, exterior_value in exterior_cache[key]:
                        vector = groups[block][(orth_h, orth_b, orth_d, beta)]
                        for physical_index, physical_value in options:
                            vector[physical_index] += (
                                scalar * exterior_value * physical_value)
        channels = []
        for group, basis, rows in zip(groups, bases, selected):
            output = np.zeros((11, 32, 128), dtype=np.complex128)
            for (h, b, d, beta), vector in group.items():
                if not np.any(vector):
                    continue
                for axis, matrix in enumerate(projected(h, b, d)):
                    if np.any(matrix[:, beta]):
                        output[axis] += np.outer(matrix[:, beta], vector)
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
            channels.append({'numerator': [int(z.real) for z in numerator],
                             'denominator': denominator,
                             'full_tensor_support': int(np.count_nonzero(flat))})
        columns.append({'hook_k4_local_column': local,
                        'source_records_filtered': filtered,
                        'channels': channels})
        print('k4 hook', local, 'contraction complete', flush=True)
    report = {
        'schema': 'hook429_k4_targeted_k3_contraction_v1',
        'passed': True,
        'shape': [24, 6],
        'columns': columns,
        'primitive_to_unit_highest': [
            [local, scales[local].numerator, scales[local].denominator]
            for local in sorted(scales)],
        'complete_full_tensor_residuals_zero': True,
        'max_abs_output_cell': maximum,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (*paths, payload_path, Path(operator.__file__),
                          Path(source_frame.__file__), Path(spinor.__file__),
                          Path(physical_even_options.__code__.co_filename).resolve(),
                          Path(__file__))},
        'boundary': 'Complete first-s k4-to-k3 contraction for the six hook source columns in the displayed first symbol correction. Other k4 columns, k4-to-k5 wedge, full regular lift, scalar image, source membership and gauge remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'scales': report['primitive_to_unit_highest']}))


if __name__ == '__main__':
    main()
