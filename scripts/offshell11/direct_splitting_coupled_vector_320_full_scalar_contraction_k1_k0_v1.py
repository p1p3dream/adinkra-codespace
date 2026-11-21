#!/usr/bin/env python3
"""Complete first-s radical contraction block k1 to k0."""

import collections
import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_source_scalar_n1_v1.json'
TARGET = BASE / 'coupled_vector_320_full_even_factor_physical_v1.json'
RULE = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_contraction_k1_k0_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, TARGET, RULE, INDEX))
    source = json.loads(SOURCE.read_text())['basis']
    target_blocks = json.loads(TARGET.read_text())['target']
    target = next(x for x in target_blocks if x['weight_doubled'] == [0, 0, 0, 0])
    assert len(target['lines']) == 2
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    raw_join = np.array(struct.unpack_from('<2048q', physical.JOIN.read_bytes(), 176))
    raw_join = raw_join.reshape(32, 32, 2)
    join = raw_join[..., 0] + 1j * raw_join[..., 1]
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

    x = np.zeros((11 * 32 * 128, 2), np.complex128)
    for col, line in enumerate(target['lines']):
        for axis, alpha, physical_index, real, imag in line['records']:
            x[(axis * 32 + alpha) * 128 + physical_index, col] += complex(real, imag)
    selected = []
    for row in range(x.shape[0]):
        if np.any(x[row]) and np.linalg.matrix_rank(x[selected + [row]]) > len(selected):
            selected.append(row)
            if len(selected) == 2:
                break
    assert len(selected) == 2
    columns = []
    for line in source:
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for kind, raw_axes, v, a, radical, value in line:
            for axes, ev in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                for j, vv in physical.vector_numerators(v):
                    if j >= 8:
                        continue
                    for beta_spin in range(16):
                        z = join[16 + beta_spin, a]
                        if z:
                            groups[(kind, axes, radical)][j * 16 + beta_spin] += (
                                value * ev * vv * phase[a] * phase[radical] * z *
                                (8 if kind == 'vector' else 1))
        y = np.zeros((11, 32, 128), np.complex128)
        for (kind, axes, radical), vector in groups.items():
            # D_beta removes its own formal radical label with coefficient +1.
            beta = radical
            for axis, matrix in enumerate(matrices(kind, axes)):
                if np.any(matrix[:, beta]):
                    y[axis] += np.outer(matrix[:, beta], vector)
        numeric = np.linalg.solve(x[selected], y.reshape(-1)[selected])
        real = [Fraction(float(z.real)).limit_denominator(1 << 20) for z in numeric]
        imag = [Fraction(float(z.imag)).limit_denominator(1 << 20) for z in numeric]
        from math import lcm
        den = lcm(*(z.denominator for z in real + imag))
        num = np.array([complex(int(a * den), int(b * den))
                        for a, b in zip(real, imag)])
        assert np.array_equal(x @ num, den * y.reshape(-1))
        assert all(z.imag == 0 for z in num)
        columns.append({'numerator': [int(z.real) for z in num],
                        'denominator': den,
                        'full_tensor_nonzero_cells': int(np.count_nonzero(y))})
    report = {
        'schema': 'coupled-vector-320-full-scalar-contraction-k1-k0-v1',
        'passed': True,
        'shape': [2, 5],
        'source_column_coordinates': columns,
        'all_full_tensor_target_basis_residuals_zero': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, TARGET, RULE, INDEX, physical.JOIN,
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'Complete first-s contraction scalar block from radical degree one to zero. Higher contraction blocks, wedge bands, integral lattice, Fhat readout and odd16 block remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': columns}))


if __name__ == '__main__':
    main()
