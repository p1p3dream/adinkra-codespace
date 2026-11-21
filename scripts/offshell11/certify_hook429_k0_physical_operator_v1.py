#!/usr/bin/env python3
"""Physical-frame degree-zero 429 hook-to-320 scalar canary."""

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = BASE / 'hook429_k0_scalar_basis_v1.json'
TARGET = OLD / 'coupled_vector_320_full_even_factor_physical_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
ACTIVE44 = OLD / 'coupled_vector_320_active_derivative_44_to_128_v1.json'
FK = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
OUT = BASE / 'hook429_k0_physical_operator_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(raw):
    return np.asarray(raw)[..., 0] + 1j * np.asarray(raw)[..., 1]


def physical44_options(pair, n):
    i, j = pair
    matrix = 2 * np.outer(n[i], n[i]) if i == j else (
        np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
    pairs = list(itertools.combinations(range(9), 2))
    return ([(k, matrix[k, k]) for k in range(8) if matrix[k, k]] +
            [(8 + k, matrix[a, b]) for k, (a, b) in enumerate(pairs)
             if matrix[a, b]])


def physical_derivative():
    active = np.zeros((16, 44, 128), dtype=np.complex128)
    for generator, source, target, real, imag in json.loads(ACTIVE44.read_text())['entries']:
        active[generator, source, target] += complex(real, imag)
    rotor = gaussian(np.frombuffer(FK.read_bytes(), dtype='<i8', count=2048,
                                   offset=176).reshape(32, 32, 2))
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) + 1j * np.rint(inverse2.imag))
    inverse2 = np.rint(inverse2.real) + 1j * np.rint(inverse2.imag)
    raw_s = gaussian(np.array(struct.unpack_from('<2048i', physical.PHYS.read_bytes(), 8))
                     .reshape(32, 32, 2))
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ raw_s
    derivative = np.einsum('ab,jb,jir->air', s, inverse2[16:, :], active,
                           optimize=True)
    assert derivative.shape == (32, 44, 128)
    return derivative


def main():
    source = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    frame = json.loads(FRAME.read_text())
    assert source['passed'] and target['passed'] and frame['passed']
    n = gaussian(frame['vector_inverse_numerator'])
    derivative = physical_derivative()
    _, c, gamma, metric, dual = operator.frame()
    target_block = next(x for x in target['target'] if x['weight_doubled'] == [0, 0, 0, 0])
    assert len(target_block['lines']) == 2
    target_matrix = np.zeros((11 * 32 * 128, 2), dtype=np.complex128)
    for col, line in enumerate(target_block['lines']):
        for axis, alpha, physical_index, real, imag in line['records']:
            target_matrix[(axis * 32 + alpha) * 128 + physical_index, col] += complex(real, imag)
    source_groups = []
    for line in source['basis']:
        groups = defaultdict(lambda: np.zeros(44, dtype=np.complex128))
        for raw_key, numerator, denominator in line:
            i, j, null_axis, k, ell = raw_key
            assert Fraction(18 * numerator, denominator).denominator == 1
            scalar = 18 * numerator // denominator
            for axis, vector_value in source_frame.choices(i):
                for form_pair, form_value in source_frame.exterior_numerators(
                        'form', (j, null_axis)).items():
                    for physical_index, physical_value in physical44_options((k, ell), n):
                        groups[(axis, *form_pair)][physical_index] += (
                            scalar * vector_value * form_value * physical_value)
        source_groups.append({key: value for key, value in groups.items() if np.any(value)})
    assert [len(g) for g in source_groups] == [162, 162]
    zero = np.zeros((32, 32), dtype=np.complex128)
    op_cache = {}
    def projected_hook(axis, b, d, sign_mode):
        key = (axis, b, d, sign_mode)
        if key not in op_cache:
            word = c @ gamma[b] @ gamma[d]
            if sign_mode:
                word = metric[b] * metric[d] * word
            raw = [zero.copy() for _ in range(11)]
            raw[axis] = word
            projected, _ = operator.jet.project(raw, dual, metric)
            op_cache[key] = projected
        return op_cache[key]
    attempts = []
    for sign_mode in (0, 1):
        outputs = np.zeros((11 * 32 * 128, 2), dtype=np.complex128)
        raw_outputs = np.zeros((11, 32, 128, 2), dtype=np.complex128)
        for col, groups in enumerate(source_groups):
            out = outputs[:, col].reshape(11, 32, 128)
            for (axis, b, d), vector in groups.items():
                effective = np.einsum('s,bsr->br', vector, derivative, optimize=True)
                word = c @ gamma[b] @ gamma[d]
                if sign_mode:
                    word = metric[b] * metric[d] * word
                raw_outputs[axis, :, :, col] += word @ effective
                for out_axis, matrix in enumerate(projected_hook(axis, b, d, sign_mode)):
                    if np.any(matrix):
                        out[out_axis] += matrix @ effective
        traces = np.zeros((32, 128, 2), dtype=np.complex128)
        for axis in range(11):
            traces += metric[axis] * np.einsum('ab,brc->arc', dual[axis], raw_outputs[axis])
        # The source prefactor 18 makes all coefficients Gaussian integers.
        assert np.array_equal(outputs, np.rint(outputs.real) + 1j * np.rint(outputs.imag))
        max_output = max(np.max(np.abs(outputs.real)), np.max(np.abs(outputs.imag)))
        max_target = max(np.max(np.abs(target_matrix.real)),
                         np.max(np.abs(target_matrix.imag)))
        assert max(max_output, 2 * 185856 * max_target) < 2**53
        coefficient = np.zeros((2, 2), dtype=np.complex128)
        coefficient[0, sign_mode] = 185856j
        residual = outputs - target_matrix @ coefficient
        assert not np.any(traces)
        assert not np.any(residual)
        assert np.count_nonzero(outputs) == 2304
        attempts.append({'metric_raised_hook_form_slots': bool(sign_mode),
                         'output_nonzero_cells': int(np.count_nonzero(outputs)),
                         'raw_gamma_trace_nonzero_cells': int(np.count_nonzero(traces)),
                         'full_target_residual_nonzero_cells': int(np.count_nonzero(residual)),
                         'coefficient_matrix': [[[int(z.real), int(z.imag)] for z in row]
                                                for row in coefficient]})
    assert np.any(target_matrix[:, 0]) and np.any(target_matrix[:, 1])
    assert not np.array_equal(target_matrix[:, 0], target_matrix[:, 1])
    inputs = [SOURCE, TARGET, FRAME, ACTIVE44, FK, physical.PHYS,
              Path(operator.__file__), Path(source_frame.__file__),
              Path(spinor.__file__), Path(physical.__file__), Path(__file__)]
    report = {
        'schema': 'hook429_k0_physical_operator_v1',
        'passed': True,
        'scope': 'Fixed physical-frame degree-zero Spin(9)-scalar hook429 to vector-spinor320 map only; no full filtered rank or irreducibility claim.',
        'source_groups': [len(x) for x in source_groups],
        'target_tensor_rows': int(target_matrix.shape[0]),
        'full_tensor_equality_cells_per_attempt': int(outputs.size),
        'source_scale': 18,
        'attempts': attempts,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'attempts': attempts}))


if __name__ == '__main__':
    main()
