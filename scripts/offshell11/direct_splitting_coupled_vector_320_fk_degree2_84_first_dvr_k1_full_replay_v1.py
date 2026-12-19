#!/usr/bin/env python3
"""Full radical-degree-one first-DVR correction replay for the finite null line."""

import collections
import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
KERNEL = BASE / 'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json'
SOURCE1 = BASE / 'coupled_vector_320_source_scalar_n1_v1.json'
FORM = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
ACTIVE = BASE / 'coupled_vector_320_active_derivative_128_to_even_v1.json'
GATE = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_defect_k1_v1.json'
FK = ROOT / 'results/constrained_construction_fock256_join_v1/normal.json.bin'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_k1_full_replay_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (KERNEL, SOURCE1, FORM, ACTIVE, GATE))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    form = json.loads(FORM.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in form['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    pairs = list(itertools.combinations(range(9), 2))

    def even_options(kind, pk, pax):
        if pk == '84':
            options = [(44 + j, z) for j, z in enumerate(wedge[triples[pax]]) if z]
        else:
            i, j = pax
            m = 2 * np.outer(n[i], n[i]) if i == j else (
                np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
            options = ([(k, m[k, k]) for k in range(8) if m[k, k]] +
                       [(8 + k, m[a, b]) for k, (a, b) in enumerate(pairs)
                        if m[a, b]])
        scale = 1 if (kind, pk) == ('form', '84') else (2 if (kind, pk) == ('form', '44')
                else 8 if pk == '84' else 16)
        return [(i, scale * z) for i, z in options]

    _, c, gamma, metric, dual = operator.frame()
    projected = {}

    def matrices(kind, axes):
        key = (kind, axes)
        if key not in projected:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128) for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            projected[key], _ = operator.jet.project(raw, dual, metric)
        return projected[key]

    # s-linear Clifford contraction of the degree-two scalar leader.
    defect_groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
    kernel = json.loads(KERNEL.read_text())['blocks'][1:]
    for multiplier, block in zip((4, -21), kernel):
        for kind, raw_axes, pk, raw_pax, raw_rad, value in block['primitive_coefficients']:
            rad = tuple(raw_rad)
            axes = tuple(raw_axes)
            for pos, beta in enumerate(rad):
                remaining = rad[1 - pos]
                coefficient = (multiplier * value * phase[rad[0]] * phase[rad[1]]
                               * ((-1) ** pos))
                for ext, ext_value in source_frame.exterior_numerators(kind, axes).items():
                    vector = defect_groups[(kind, ext, remaining, beta)]
                    for physical_index, physical_value in even_options(kind, pk, tuple(raw_pax)):
                        vector[physical_index] += coefficient * ext_value * physical_value
    defect = np.zeros((16, 11, 32, 128), np.complex128)
    for (kind, axes, remaining, beta), vector in defect_groups.items():
        for axis, matrix in enumerate(matrices(kind, axes)):
            if np.any(matrix[:, beta]):
                defect[remaining, axis] += np.outer(matrix[:, beta], vector)

    # Active diagonal image of the proposed invariant degree-one correction.
    active = np.zeros((16, 128, 128), np.complex128)
    for generator, source, target, real, imag in json.loads(ACTIVE.read_text())['entries']:
        active[generator, source, target] += complex(real, imag)
    raw = np.frombuffer(FK.read_bytes(), dtype='<i8', count=2048,
                        offset=176).reshape(32, 32, 2)
    rotor = raw[..., 0] + 1j * raw[..., 1]
    inverse2 = 2 * np.linalg.inv(rotor)
    assert np.array_equal(inverse2, np.rint(inverse2.real) +
                          1j * np.rint(inverse2.imag))
    spinor_raw = np.array(struct.unpack_from('<2048i', physical.PHYS.read_bytes(), 8))
    spinor_raw = spinor_raw.reshape(32, 32, 2)
    spinor_raw = spinor_raw[..., 0] + 1j * spinor_raw[..., 1]
    gg = np.array(spinor.read_gamma())
    s = (gg[1] - gg[6]) @ spinor_raw
    derivative = np.einsum('ab,jb,jsr->asr', s, inverse2[16:, :], active, optimize=True)
    join_raw = np.array(struct.unpack_from('<2048q', physical.JOIN.read_bytes(), 176))
    join_raw = join_raw.reshape(32, 32, 2)
    join = join_raw[..., 0] + 1j * join_raw[..., 1]
    source1 = json.loads(SOURCE1.read_text())['basis']
    correction_groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
    mutation_groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
    for coefficient, line in ((11, source1[0]), (33, source1[3])):
        for kind, raw_axes, v, a, radical, value in line:
            for ext, ext_value in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                for j, vector_value in physical.vector_numerators(v):
                    if j >= 8:
                        continue
                    for beta in range(16):
                        z = join[16 + beta, a]
                        if z:
                            item = (value * ext_value * vector_value *
                                phase[a] * phase[radical] * z *
                                (8 if kind == 'vector' else 1))
                            correction_groups[(kind, ext, radical)][j * 16 + beta] += coefficient * item
                            if coefficient == 11:
                                mutation_groups[(kind, ext, radical)][j * 16 + beta] += item
    correction = np.zeros_like(defect)
    mutation = np.zeros_like(defect)
    for groups, output in ((correction_groups, correction),
                           (mutation_groups, mutation)):
        for (kind, axes, radical), vector in groups.items():
            if not np.any(vector):
                continue
            effective = np.einsum('s,bsr->br', vector, derivative, optimize=True)
            for axis, matrix in enumerate(matrices(kind, axes)):
                output[radical, axis] += matrix @ effective
    residual = 384 * defect - 1j * correction
    assert not np.any(residual), (int(np.count_nonzero(residual)),
                                  float(np.max(np.abs(residual))))
    altered = 384 * defect - 1j * (correction + mutation)
    assert np.any(altered)
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-first-dvr-k1-full-replay-v1',
        'passed': True,
        'source_radical_degree': 2,
        'first_s_target_radical_degree': 1,
        'full_target_cells_checked': int(residual.size),
        'first_s_defect_nonzero_cells': int(np.count_nonzero(defect)),
        'degree1_active_correction_nonzero_cells': int(np.count_nonzero(correction)),
        'full_residual_nonzero_cells': 0,
        'identity': '384*first_s_defect(4*K84a-21*K84b)-i*active_image(11*S1[0]+33*S1[3])=0',
        'one_source_coefficient_mutation_changed_cells': int(np.count_nonzero(altered)),
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (KERNEL, SOURCE1, FORM, ACTIVE, GATE, FK,
                          physical.PHYS, physical.JOIN,
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'Full 16x11x32x128 radical-degree-one first-s cancellation only. Higher radical degrees and regular-DVR kernel lift remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'cells': int(residual.size)}))


if __name__ == '__main__':
    main()
