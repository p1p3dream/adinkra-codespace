#!/usr/bin/env python3
"""Exact degree-three hook contraction on the targeted scalar source lines."""

import collections
import gzip
import hashlib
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
from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k3_targeted_scalar_basis_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k2_v1.json'
TARGET = OLD / 'coupled_vector_320_even_factor_36_84_physical_v1.json'
OLD_CONTRACTION = OLD / 'coupled_vector_320_full_scalar_contraction_k3_k2_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
K3_SEAL = BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
COKERNEL = BASE / 'hook429_k2_active_cokernel_v1.json'
OUT = BASE / 'hook429_k3_targeted_k2_contraction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (SOURCE, RADICAL, TARGET, OLD_CONTRACTION, OLD_NORMAL,
             K3_SEAL, HEADS, COKERNEL)
    data = [json.loads(path.read_text()) for path in paths]
    assert all(row['passed'] for row in data)
    source_report, radical, target, old_contraction, old_normal, \
        k3_seal, heads, cokernel = data
    payload_path = ROOT / source_report['payload_path']
    assert sha(payload_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(payload_path.read_bytes()))['lines']
    assert [row['hook_k3_local_column'] for row in source] == [
        2, 4, 5, 8, 9, 10, 14, 18, 21]
    functionals = [{tuple(sorted(15 - a for a in axes)): -value
                    for axes, value in block['basis_support']}
                   for block in radical['irreps']]
    relevant = {tuple(sorted((*pair, beta)))
                for functional in functionals for pair in functional
                for beta in range(16) if beta not in pair}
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
    assert [basis.shape[1] for basis in bases] == [8, 8]
    columns = {}
    maximum = 0
    for line in source:
        local = line['hook_k3_local_column']
        groups = [collections.defaultdict(
            lambda: np.zeros(128, dtype=np.complex128)) for _ in functionals]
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
            for beta in rad:
                pair = tuple(a for a in rad if a != beta)
                sign = (-1) ** rad.index(beta)
                for block, functional in enumerate(functionals):
                    factor = functional.get(pair)
                    if factor is None:
                        continue
                    scalar = value * radical_phase * sign * factor
                    for orth_h, orth_b, orth_d, exterior_value in exterior_cache[key]:
                        destination = groups[block][
                            (orth_h, orth_b, orth_d, beta)]
                        for physical_index, physical_value in physical_options:
                            destination[physical_index] += (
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
        columns[local] = {'hook_k3_local_column': local,
                          'source_records_filtered': filtered,
                          'channels': channels}
        print('k3 hook', local, 'contraction complete', flush=True)
    candidate = heads['old_projection_rank_five_primitive_active_null_sections'][1]
    assert [local for local, _, _ in candidate['hook_k3_local_coefficients']] == [2, 4, 5, 8]
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in old_normal['primitive_source_scales_k0_k4']}
    hook_scales = [Fraction(*pair) for pair in
                   k3_seal['hook_primitive_to_unit_highest']]
    old_value = ZERO
    for col, real, imaginary in candidate['old_coefficients']:
        channel = old_contraction['source_column_coordinates_by_radical_type'][col - 20][1]
        old_value += G(Fraction(real), Fraction(imaginary)) * G(
            Fraction(channel['numerator'][4], channel['denominator']) / old_scales[col])
    hook_value = ZERO
    for local, real, imaginary in candidate['hook_k3_local_coefficients']:
        channel = columns[local]['channels'][1]
        hook_value += G(Fraction(real), Fraction(imaginary)) * G(
            Fraction(channel['numerator'][4], channel['denominator']) / hook_scales[local])
    total = old_value + hook_value
    assert cokernel['left_cokernel_functional'] == [[12, 1, 1, 0, 1]]
    report = {
        'schema': 'hook429_k3_targeted_k2_contraction_v1',
        'passed': True,
        'targeted_columns': [columns[k] for k in sorted(columns)],
        'complete_full_tensor_residuals_zero': True,
        'max_abs_output_cell': maximum,
        'mixed_head_index': 1,
        'degree2_active_cokernel_old_contraction': [
            old_value.r.numerator, old_value.r.denominator,
            old_value.i.numerator, old_value.i.denominator],
        'degree2_active_cokernel_hook_contraction': [
            hook_value.r.numerator, hook_value.r.denominator,
            hook_value.i.numerator, hook_value.i.denominator],
        'degree2_active_cokernel_total_contraction': [
            total.r.numerator, total.r.denominator,
            total.i.numerator, total.i.denominator],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (*paths, payload_path, physical.JOIN,
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__), Path(physical.__file__),
                          Path(__file__))},
        'boundary': 'Complete k3-to-k2 contraction on nine targeted hook lines, including the four used in the displayed mixed head. The cokernel coordinate is only a necessary regularity check. Higher-grade corrections, scalar image, source membership and gauge remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'old': report['degree2_active_cokernel_old_contraction'],
                      'hook': report['degree2_active_cokernel_hook_contraction'],
                      'total': report['degree2_active_cokernel_total_contraction']}))


if __name__ == '__main__':
    main()
