#!/usr/bin/env python3
"""Full physical-tensor degree-three-to-four wedge for all hook lines."""

import collections
import gzip
import hashlib
import itertools
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical
from certify_hook429_k1_active_factor_v1 import selected_rows


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k3_full_scalar_basis_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k4_v1.json'
TARGET = OLD / 'coupled_vector_320_even_factor_degree4_physical_v1.json'
TARGETED = BASE / 'hook429_k3_targeted_k4_wedge_v1.json'
OUT = BASE / 'hook429_k3_full_k4_wedge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source_report = json.loads(SOURCE.read_text())
    radical_report = json.loads(RADICAL.read_text())
    target_report = json.loads(TARGET.read_text())
    assert all(row['passed'] for row in
               (source_report, radical_report, target_report))
    payload_path = ROOT / source_report['payload_path']
    assert sha(payload_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(payload_path.read_bytes()))['lines']
    assert [row['hook_k3_local_column'] for row in source] == list(range(24))
    highest = radical_report['irreps']
    functionals = [{tuple(sorted(15 - a for a in axes)): value
                    for axes, value in block['basis_support']}
                   for block in highest]
    relevant = set()
    for functional in functionals:
        for quad in functional:
            relevant.update(itertools.combinations(quad, 3))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    join_raw = np.array(struct.unpack_from(
        '<2048q', physical.JOIN.read_bytes(), 176)).reshape(32, 32, 2)
    join = join_raw[..., 0] + 1j * join_raw[..., 1]
    spin_options = {
        a: [(s, phase[a] * join[16 + s, a])
            for s in range(16) if join[16 + s, a]]
        for a in range(16)}
    vector_options = {
        v: [(j, value) for j, value in physical.vector_numerators(v)
            if j < 8]
        for v in range(9)}
    _, charge, gamma, metric, dual = operator.frame()
    projected_cache = {}
    exterior_cache = {}

    def projected(h, b, d):
        key = h, b, d
        if key not in projected_cache:
            raw = [np.zeros((32, 32), dtype=np.complex128)
                   for _ in range(11)]
            raw[h] = charge @ gamma[b] @ gamma[d]
            projected_cache[key], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[key]

    bases = []
    rows_by_block = []
    for block in target_report['target']:
        basis = np.zeros((11 * 32 * 128, len(block['lines'])),
                         dtype=np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical_index, real, imaginary in line['records']:
                basis[(axis * 32 + alpha) * 128 + physical_index, col] += (
                    complex(real, imaginary))
        bases.append(basis)
        rows_by_block.append(selected_rows(basis, 65537))
    assert sum(basis.shape[1] for basis in bases) == 32
    columns = []
    maximum = 0
    for line in source:
        groups = [collections.defaultdict(
            lambda: np.zeros(128, dtype=np.complex128)) for _ in highest]
        filtered = 0
        for raw_hook, vector, spin, raw_rad, value in line[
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
            radical_phase = phase[rad[0]] * phase[rad[1]] * phase[rad[2]]
            physical_options = [(j * 16 + s, vector_value * spin_value)
                                for j, vector_value in vector_options[vector]
                                for s, spin_value in spin_options[spin]]
            for beta in range(16):
                new = 15 - beta
                if new in rad:
                    continue
                quad = tuple(sorted((*rad, new)))
                sign = -1 if sum(new > old for old in rad) & 1 else 1
                for block, functional in enumerate(functionals):
                    factor = functional.get(quad)
                    if factor is None:
                        continue
                    scalar = value * radical_phase * (-phase[beta]) * sign * factor
                    for orth_h, orth_b, orth_d, exterior_value in exterior_cache[key]:
                        target_vector = groups[block][
                            (orth_h, orth_b, orth_d, beta)]
                        for physical_index, physical_value in physical_options:
                            target_vector[physical_index] += (
                                scalar * exterior_value * physical_value)
        channels = []
        for group, basis, selected in zip(groups, bases, rows_by_block):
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
            numeric = np.linalg.solve(basis[selected], flat[selected])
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
                             'full_tensor_residual_nonzero_cells': 0,
                             'full_tensor_support': int(np.count_nonzero(flat))})
        columns.append({'hook_k3_local_column': line['hook_k3_local_column'],
                        'source_records_filtered': filtered,
                        'channels': channels})
        print(f"k3 hook {line['hook_k3_local_column']} wedge complete", flush=True)
    targeted = json.loads(TARGETED.read_text())
    assert targeted['passed']
    targeted_columns = {row['hook_k3_local_column']: row for row in targeted['columns']}
    assert len(targeted_columns) == 9
    assert all(row == targeted_columns[row['hook_k3_local_column']]
               for row in columns if row['hook_k3_local_column'] in targeted_columns)
    report = {
        'schema': 'hook429_k3_full_k4_wedge_v1',
        'passed': True,
        'shape': [32, len(columns)],
        'columns': columns,
        'maximum_absolute_full_tensor_output_cell': maximum,
        'projected_hook_tensor_groups_cached': len(projected_cache),
        'all_full_tensor_residuals_zero': True,
        'nine_targeted_columns_replayed_exactly': True,
        'boundary': 'Complete degree-three-to-four radical wedge on all 24 primitive hook scalar lines, with exact-range full physical-tensor equality and nine targeted-column replays. Unit-highest scalar normalization, old/hook regular join, degree-three contraction, higher-degree corrections and Fhat image remain separate.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, payload_path, RADICAL, TARGET, TARGETED, physical.JOIN,
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__), Path(physical.__file__),
                          Path(selected_rows.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'shape': report['shape'],
                      'maximum': maximum}))


if __name__ == '__main__':
    main()
