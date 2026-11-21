#!/usr/bin/env python3
"""Complete first-s radical contraction block k4 to k3."""

import collections
import gzip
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
SOURCE = BASE / 'coupled_vector_320_full_scalar_source_k4_v1.json'
FORM = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k3_v1.json'
TARGET = BASE / 'coupled_vector_320_odd_factor_degree3_physical_v1.json'
RULE = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_contraction_k4_k3_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, FORM, RADICAL, TARGET, RULE, INDEX))
    source_report = json.loads(SOURCE.read_text())
    source = []
    for shard in source_report['shards']:
        source.extend(json.loads(gzip.decompress(
            (ROOT / shard['payload_path']).read_bytes()))['lines'])
    assert len(source) == 25
    high = json.loads(RADICAL.read_text())['irreps']
    functionals = [{tuple(sorted(15 - a for a in indices)): -value
                    for indices, value in block['basis_support']}
                   for block in high]
    relevant = set().union(*(set(e) for e in functionals))
    frame = json.loads(FORM.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in frame['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    pairs = list(itertools.combinations(range(9), 2))

    def even_options(pk, pax):
        if pk == '84':
            return [(44 + j, z) for j, z in enumerate(wedge[triples[pax]]) if z]
        i, j = pax
        m = 2 * np.outer(n[i], n[i]) if i == j else (
            np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
        return ([(k, m[k, k]) for k in range(8) if m[k, k]] +
                [(8 + k, m[a, b]) for k, (a, b) in enumerate(pairs) if m[a, b]])

    phase, _ = spinor.phase_adapter(spinor.read_gamma())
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
    selected = []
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
        selected.append(rows)
    columns = []
    for block in source:
        groups = [collections.defaultdict(lambda: np.zeros(128, np.complex128))
                  for _ in high]
        for kind, raw_axes, pk, raw_pax, raw_rad, value in block['primitive_coefficients']:
            rad = tuple(raw_rad)
            if not any(tuple(a for i, a in enumerate(rad) if i != pos) in relevant
                       for pos in range(4)):
                continue
            scale = 1 if (kind, pk) == ('form', '84') else (
                2 if (kind, pk) == ('form', '44') else 8 if pk == '84' else 16)
            for axes, ev in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                rf = int(np.prod([phase[a] for a in rad]))
                for pos, beta in enumerate(rad):
                    triple = tuple(a for i, a in enumerate(rad) if i != pos)
                    for channel, functional in enumerate(functionals):
                        if triple not in functional:
                            continue
                        vector = groups[channel][(kind, axes, beta)]
                        scalar = value * rf * (-1) ** pos * functional[triple]
                        for j, pv in even_options(pk, tuple(raw_pax)):
                            vector[j] += scalar * scale * ev * pv
        channels = []
        for group, x, rows in zip(groups, bases, selected):
            y = np.zeros((11, 32, 128), np.complex128)
            for (kind, axes, beta), vector in group.items():
                for axis, matrix in enumerate(matrices(kind, axes)):
                    if np.any(matrix[:, beta]):
                        y[axis] += np.outer(matrix[:, beta], vector)
            numeric = np.linalg.solve(x[rows], y.reshape(-1)[rows])
            real = [Fraction(float(z.real)).limit_denominator(1 << 20) for z in numeric]
            imag = [Fraction(float(z.imag)).limit_denominator(1 << 20) for z in numeric]
            from math import lcm
            den = lcm(*(z.denominator for z in real + imag))
            num = np.array([complex(int(a * den), int(b * den))
                            for a, b in zip(real, imag)])
            assert np.array_equal(x @ num, den * y.reshape(-1))
            assert all(z.imag == 0 for z in num)
            channels.append({'numerator': [int(z.real) for z in num],
                             'denominator': den,
                             'full_tensor_nonzero_cells': int(np.count_nonzero(y))})
        columns.append(channels)
        print(f'column {len(columns)}/25 complete', flush=True)
    assert sum(len(block['lines']) for block in target) == 24
    report = {
        'schema': 'coupled-vector-320-full-scalar-contraction-k4-k3-v1',
        'passed': True,
        'shape': [24, 25],
        'source_column_coordinates_by_radical_type': columns,
        'all_full_tensor_target_basis_residuals_zero': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, FORM, RADICAL, TARGET, RULE, INDEX,
                          *(ROOT / shard['payload_path'] for shard in source_report['shards']),
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'Complete first-s contraction scalar block from radical degree four to three in pinned highest bases. Higher bands, common integral lattice, Fhat readout and odd16 block remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(columns)}))


if __name__ == '__main__':
    main()
