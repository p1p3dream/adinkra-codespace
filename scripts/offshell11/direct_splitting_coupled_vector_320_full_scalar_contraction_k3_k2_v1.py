#!/usr/bin/env python3
"""Complete first-s radical contraction block from degree three to two."""

import collections
import gzip
import hashlib
import json
import struct
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k2_v1.json'
TARGET = BASE / 'coupled_vector_320_even_factor_36_84_physical_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
RULE = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
OLD_KERNEL = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json'
OLD_DVR = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_k2_affine_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_contraction_k3_k2_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, RADICAL, TARGET, INDEX, RULE))
    source_report = json.loads(SOURCE.read_text())
    source = json.loads(gzip.decompress(
        (ROOT / source_report['payload_path']).read_bytes()))['blocks']
    assert len(source) == 19
    highest = json.loads(RADICAL.read_text())['irreps']
    # The pinned degree-two highest covectors carry the opposite sign.
    functionals = [{tuple(sorted(15 - a for a in axes)): -value
                    for axes, value in block['basis_support']}
                   for block in highest]
    relevant = set()
    for functional in functionals:
        for pair in functional:
            for beta in range(16):
                if beta not in pair:
                    relevant.add(tuple(sorted((*pair, beta))))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    join_raw = np.array(struct.unpack_from('<2048q', physical.JOIN.read_bytes(),
                                           176)).reshape(32, 32, 2)
    join = join_raw[..., 0] + 1j * join_raw[..., 1]
    spin_options = {a: [(s, phase[a] * join[16 + s, a])
                        for s in range(16) if join[16 + s, a]]
                    for a in range(16)}
    vector_options = {v: [(j, value) for j, value in
                          physical.vector_numerators(v) if j < 8]
                      for v in range(9)}
    _, charge, gamma, metric, dual = operator.frame()
    projected_cache = {}
    exterior_cache = {}

    def projected(kind, axes):
        key = (kind, axes)
        if key not in projected_cache:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, charge, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128)
                       for _ in range(11)]
                raw[axes[0]] = charge.astype(np.complex128)
            projected_cache[key], _ = operator.jet.project(raw, dual, metric)
        return projected_cache[key]

    target = json.loads(TARGET.read_text())['target']
    bases = []
    selected = []
    for block in target:
        matrix = np.zeros((11 * 32 * 128, len(block['lines'])), np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical_index, real, imag in line['records']:
                matrix[(axis * 32 + alpha) * 128 + physical_index, col] += complex(real, imag)
        rows = []
        for row in range(matrix.shape[0]):
            if np.any(matrix[row]) and np.linalg.matrix_rank(matrix[rows + [row]]) > len(rows):
                rows.append(row)
                if len(rows) == matrix.shape[1]:
                    break
        assert len(rows) == matrix.shape[1]
        bases.append(matrix)
        selected.append(rows)

    columns = []
    max_abs_output = 0
    for line_index, line in enumerate(source):
        groups = [collections.defaultdict(
            lambda: np.zeros(128, dtype=np.complex128)) for _ in highest]
        for kind, raw_axes, vector, spin, raw_rad, value in line['primitive_coefficients']:
            rad = tuple(raw_rad)
            if rad not in relevant:
                continue
            axes = tuple(raw_axes)
            if (kind, axes) not in exterior_cache:
                exterior_cache[(kind, axes)] = source_frame.exterior_numerators(kind, axes)
            radical_phase = phase[rad[0]] * phase[rad[1]] * phase[rad[2]]
            for beta in rad:
                pair = tuple(a for a in rad if a != beta)
                sign = (-1) ** rad.index(beta)
                for block, functional in enumerate(functionals):
                    if pair not in functional:
                        continue
                    scalar = value * radical_phase * sign
                    scalar *= functional[pair] * (8 if kind == 'vector' else 1)
                    for exterior, exterior_value in exterior_cache[(kind, axes)].items():
                        destination = groups[block][(kind, exterior, beta)]
                        for j, vector_value in vector_options[vector]:
                            for s, spin_value in spin_options[spin]:
                                destination[j * 16 + s] += (
                                    scalar * exterior_value * vector_value * spin_value)
        channels = []
        for group, basis, rows in zip(groups, bases, selected):
            output = np.zeros((11, 32, 128), np.complex128)
            for (kind, axes, beta), vector in group.items():
                if not np.any(vector):
                    continue
                for axis, matrix in enumerate(projected(kind, axes)):
                    if np.any(matrix[:, beta]):
                        output[axis] += np.outer(matrix[:, beta], vector)
            flat = output.reshape(-1)
            max_abs_output = max(max_abs_output,
                                 int(np.max(np.abs(flat))) if len(flat) else 0)
            numeric = np.linalg.solve(basis[rows], flat[rows])
            real = [Fraction(float(z.real)).limit_denominator(1 << 20)
                    for z in numeric]
            imag = [Fraction(float(z.imag)).limit_denominator(1 << 20)
                    for z in numeric]
            denominator = lcm(*(x.denominator for x in real + imag))
            coefficients = np.array([complex(int(a * denominator),
                                             int(b * denominator))
                                     for a, b in zip(real, imag)])
            assert max_abs_output < 2 ** 53
            assert np.array_equal(basis @ coefficients, denominator * flat)
            assert all(z.imag == 0 for z in coefficients)
            channels.append({'numerator': [int(z.real) for z in coefficients],
                             'denominator': denominator,
                             'highest_contracted_tensor_nonzero_cells':
                             int(np.count_nonzero(flat))})
        columns.append(channels)
        print(f'column {line_index + 1}/19 complete', flush=True)
    assert sum(len(x['lines']) for x in target) == 16
    archived_kernel = json.loads(OLD_KERNEL.read_text())['blocks']
    archived_dvr = json.loads(OLD_DVR.read_text())
    offset = 0
    for block, old in enumerate(archived_kernel):
        expected = [[Fraction(value,
                              archived_dvr['common_target_coordinate_denominator'])
                     for value in channel]
                    for channel in archived_dvr[
                        'degree3_homogeneous_target_coordinates_by_type'][block]]
        combined = [[Fraction(0) for _ in channel] for channel in expected]
        old_scale = Fraction(old['invariant_pairing_denominator'],
                             old['primitive_gcd'])
        for j, coefficient in enumerate(old['highest_source_coefficients']):
            if not coefficient:
                continue
            current = source_report['blocks'][offset + j]
            new_scale = Fraction(current['invariant_pairing_denominator'],
                                 current['primitive_gcd'])
            factor = coefficient * old_scale / new_scale
            for channel_index, channel in enumerate(columns[offset + j]):
                for row, value in enumerate(channel['numerator']):
                    combined[channel_index][row] += (
                        factor * Fraction(value, channel['denominator']))
        assert combined == expected
        offset += len(old['highest_source_coefficients'])
    assert offset == 19
    report = {
        'schema': 'coupled-vector-320-full-scalar-contraction-k3-k2-v1',
        'passed': True, 'shape': [16, 19],
        'source_column_coordinates_by_radical_type': columns,
        'all_full_tensor_target_basis_residuals_zero': True,
        'two_archived_homogeneous_dvr_defect_replays': True,
        'max_abs_output_cell': max_abs_output,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, ROOT / source_report['payload_path'], RADICAL,
                          TARGET, INDEX, RULE, OLD_KERNEL, OLD_DVR, physical.JOIN,
                          Path(source_frame.__file__),
                          Path(operator.__file__), Path(__file__))},
        'boundary': 'Complete first-s radical contraction block from degree three to two in pinned highest bases. Integral coevaluation normalization, remaining bands, Fhat readout, and odd16 block remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shape': [16, 19], 'max_abs_output_cell': max_abs_output}))


if __name__ == '__main__':
    main()
