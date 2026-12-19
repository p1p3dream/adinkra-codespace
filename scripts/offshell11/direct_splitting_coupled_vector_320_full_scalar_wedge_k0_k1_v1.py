#!/usr/bin/env python3
"""Complete k0-to-k1 scalar radical-wedge block in the pinned factor basis."""

import collections
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_morita_source_scalar_n0_v1.json'
FORM = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
TARGET = BASE / 'coupled_vector_320_target_projected_spinor_frame_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
KNOWN = BASE / 'coupled_vector_320_fk_n0_first_lift_factor_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_wedge_k0_k1_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, FORM, TARGET, INDEX, KNOWN))
    source = json.loads(SOURCE.read_text())['basis']
    frame = json.loads(FORM.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in frame['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triple = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    _, c, gamma, metric, dual = operator.frame()
    projected = {}
    target = json.loads(TARGET.read_text())['lines']
    rows = 11 * 32 * 128
    x = np.zeros((rows, len(target)), np.complex128)
    for col, line in enumerate(target):
        for axis, alpha, physical, real, imag in line['records']:
            x[(axis * 32 + alpha) * 128 + physical, col] += complex(real, imag)
    selected = []
    for row in range(rows):
        if np.any(x[row]) and np.linalg.matrix_rank(x[selected + [row]]) > len(selected):
            selected.append(row)
            if len(selected) == len(target):
                break
    assert len(selected) == 8
    coordinates = []
    supports = []
    for line in source:
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for kind, raw_axes, pk, pax, value in line:
            assert kind == 'form' and pk == '84'
            for axes, ev in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                vector = groups[(kind, axes)]
                for j, pv in enumerate(wedge[triple[tuple(pax)]]):
                    if pv:
                        vector[44 + j] += value * ev * pv
        y = np.zeros((11, 32, 128), np.complex128)
        for (kind, axes), vector in groups.items():
            if axes not in projected:
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
                projected[axes], _ = operator.jet.project(raw, dual, metric)
            for axis, matrix in enumerate(projected[axes]):
                if np.any(matrix[:, 0]):
                    y[axis] += -phase[0] * np.outer(matrix[:, 0], vector)
        numeric = np.linalg.solve(x[selected], y.reshape(-1)[selected])
        real = [Fraction(float(z.real)).limit_denominator(1 << 20) for z in numeric]
        imag = [Fraction(float(z.imag)).limit_denominator(1 << 20) for z in numeric]
        from math import lcm
        den = lcm(*(z.denominator for z in real + imag))
        num = np.array([complex(int(a * den), int(b * den))
                        for a, b in zip(real, imag)])
        assert np.array_equal(x @ num, den * y.reshape(-1))
        assert all(z.imag == 0 for z in num)
        coordinates.append({'numerator': [int(z.real) for z in num],
                            'denominator': den})
        supports.append(int(np.count_nonzero(y)))
    assert coordinates[1] == {'numerator': [0, 0, -24, 0, 0, 0, 4, 0],
                              'denominator': 1}
    report = {
        'schema': 'coupled-vector-320-full-scalar-wedge-k0-k1-v1',
        'passed': True,
        'shape': [8, 2],
        'source_column_coordinates': coordinates,
        'highest_contracted_full_tensor_nonzero_cells': supports,
        'full_tensor_target_basis_residual_nonzero': 0,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, FORM, TARGET, INDEX, KNOWN,
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'Complete first off-diagonal wedge block at radical grades 0 to 1, in the pinned factor highest normalization. The higher wedge bands, invariant integral lattice, Fhat readout and odd16 matrix are open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'coordinates': coordinates}))


if __name__ == '__main__':
    main()
