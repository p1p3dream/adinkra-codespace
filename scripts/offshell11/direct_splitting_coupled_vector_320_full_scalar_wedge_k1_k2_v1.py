#!/usr/bin/env python3
"""Complete k1-to-k2 scalar radical-wedge block in pinned highest bases."""

import collections
import hashlib
import itertools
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
RADICAL = BASE / 'coupled_vector_320_radical_highest_k2_v1.json'
TARGET = BASE / 'coupled_vector_320_even_factor_36_84_physical_v1.json'
KNOWN = BASE / 'coupled_vector_320_fk_n0_second_lift_factor_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_wedge_k1_k2_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, RADICAL, TARGET, KNOWN, INDEX))
    source = json.loads(SOURCE.read_text())['basis']
    high = json.loads(RADICAL.read_text())['irreps']
    functional = [{tuple(sorted(15 - a for a in indices)): -value
                   for indices, value in block['basis_support']}
                  for block in high]
    assert functional == [{(12, 15): 1, (13, 14): -1}, {(14, 15): -1}]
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

    target = json.loads(TARGET.read_text())['target']
    bases = []
    selected_rows = []
    for block in target:
        x = np.zeros((11 * 32 * 128, len(block['lines'])), np.complex128)
        for col, line in enumerate(block['lines']):
            for axis, alpha, physical_index, real, imag in line['records']:
                x[(axis * 32 + alpha) * 128 + physical_index, col] += complex(real, imag)
        rows = []
        for row in range(x.shape[0]):
            if np.any(x[row]) and np.linalg.matrix_rank(x[rows + [row]]) > len(rows):
                rows.append(row)
                if len(rows) == x.shape[1]:
                    break
        assert len(rows) == x.shape[1]
        bases.append(x)
        selected_rows.append(rows)
    columns = []
    for line in source:
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for kind, raw_axes, v, a, radical, value in line:
            for axes, ext_value in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                for j, vector_value in physical.vector_numerators(v):
                    if j >= 8:
                        continue
                    for beta in range(16):
                        z = join[16 + beta, a]
                        if z:
                            groups[(kind, axes, radical)][j * 16 + beta] += (
                                value * ext_value * vector_value * phase[a] *
                                phase[radical] * z * (8 if kind == 'vector' else 1))
        outputs = [np.zeros((11, 32, 128), np.complex128) for _ in high]
        for (kind, axes, radical), vector in groups.items():
            for beta in range(16):
                new = 15 - beta
                if new == radical:
                    continue
                pair = tuple(sorted((radical, new)))
                orientation = -1 if new > radical else 1
                for block, ell in enumerate(functional):
                    if pair not in ell:
                        continue
                    scalar = -phase[beta] * orientation * ell[pair]
                    for axis, matrix in enumerate(matrices(kind, axes)):
                        if np.any(matrix[:, beta]):
                            outputs[block][axis] += scalar * np.outer(matrix[:, beta], vector)
        channels = []
        for output, x, rows in zip(outputs, bases, selected_rows):
            numeric = np.linalg.solve(x[rows], output.reshape(-1)[rows])
            real = [Fraction(float(z.real)).limit_denominator(1 << 20) for z in numeric]
            imag = [Fraction(float(z.imag)).limit_denominator(1 << 20) for z in numeric]
            from math import lcm
            den = lcm(*(z.denominator for z in real + imag))
            num = np.array([complex(int(a * den), int(b * den))
                            for a, b in zip(real, imag)])
            assert np.array_equal(x @ num, den * output.reshape(-1))
            assert all(z.imag == 0 for z in num)
            channels.append({'numerator': [int(z.real) for z in num],
                             'denominator': den,
                             'highest_contracted_tensor_nonzero_cells': int(np.count_nonzero(output))})
        columns.append(channels)
    from math import lcm
    combined = []
    for block in range(2):
        den = lcm(*(columns[j][block]['denominator'] for j in (0, 3, 4)))
        values = [sum(coefficient * columns[j][block]['numerator'][r] *
                      (den // columns[j][block]['denominator'])
                      for j, coefficient in ((0, 1), (3, 1), (4, -21)))
                  for r in range(8)]
        combined.append((values, den))
    known = json.loads(KNOWN.read_text())['channels']
    assert all(values == record['target_highest_coordinates'] and den == 1
               for (values, den), record in zip(combined, known))
    report = {
        'schema': 'coupled-vector-320-full-scalar-wedge-k1-k2-v1',
        'passed': True,
        'shape': [16, 5],
        'source_column_coordinates_by_radical_type': columns,
        'known_combination_replayed': [1, 0, 0, 1, -21],
        'all_full_tensor_target_basis_residuals_zero': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, RADICAL, TARGET, KNOWN, INDEX,
                          physical.JOIN, Path(source_frame.__file__),
                          Path(operator.__file__), Path(__file__))},
        'boundary': 'Complete first-to-second radical wedge scalar block in pinned highest bases. Remaining wedge bands, contraction bands, integral lattice, Fhat readout and odd16 block remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(columns)}))


if __name__ == '__main__':
    main()
