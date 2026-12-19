#!/usr/bin/env python3
"""Complete k4-to-k5 scalar radical-wedge block in pinned highest bases."""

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
SOURCE_RADICAL = BASE / 'coupled_vector_320_radical_highest_k4_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k5_v1.json'
TARGET = BASE / 'coupled_vector_320_full_odd_factor_physical_v1.json'
FORM = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
KNOWN = BASE / 'coupled_vector_320_fk_degree2_84_survivor_zero_tail_v1.json'
OLD = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_wedge_k4_k5_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (SOURCE, SOURCE_RADICAL, RADICAL, TARGET, FORM, KNOWN, OLD, INDEX))
    source_report = json.loads(SOURCE.read_text())
    source = []
    for shard in source_report['shards']:
        source.extend(json.loads(gzip.decompress(
            (ROOT / shard['payload_path']).read_bytes()))['lines'])
    assert len(source) == 25
    high = json.loads(RADICAL.read_text())['irreps']
    ell = [{tuple(sorted(15 - a for a in indices)): value
            for indices, value in block['basis_support']}
           for block in high]
    relevant = set().union(*(set(e) for e in ell))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    frame = json.loads(FORM.read_text())
    n = np.array([[complex(*z) for z in row]
                  for row in frame['vector_inverse_numerator']])
    wedge = bridge.wedge3(n)
    triples = {t: i for i, t in enumerate(itertools.combinations(range(9), 3))}
    pairs = list(itertools.combinations(range(9), 2))

    def even_options(kind, axes):
        if kind == '84':
            return [(44 + j, z) for j, z in enumerate(wedge[triples[axes]]) if z]
        i, j = axes
        m = 2 * np.outer(n[i], n[i]) if i == j else (
            np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
        return ([(k, m[k, k]) for k in range(8) if m[k, k]] +
                [(8 + k, m[a, b]) for k, (a, b) in enumerate(pairs) if m[a, b]])

    _, c, gamma, metric, dual = operator.frame()
    cache = {}

    def projected(kind, axes):
        key = (kind, axes)
        if key not in cache:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128) for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            cache[key], _ = operator.jet.project(raw, dual, metric)
        return cache[key]

    target_by_weight = {tuple(block['weight_doubled']): block
                        for block in json.loads(TARGET.read_text())['target']}
    target = [target_by_weight[tuple(block['highest_weight'])] for block in high]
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
    for line in source:
        groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
        for kind, raw_axes, pk, raw_pax, raw_rad, value in line['primitive_coefficients']:
            rad = tuple(raw_rad)
            if not any(tuple(sorted((*rad, 15 - beta))) in relevant
                       for beta in range(16) if 15 - beta not in rad):
                continue
            rf = int(np.prod([phase[a] for a in rad]))
            scale = 1 if (kind, pk) == ('form', '84') else (
                2 if (kind, pk) == ('form', '44') else 8 if pk == '84' else 16)
            for axes, ev in source_frame.exterior_numerators(kind, tuple(raw_axes)).items():
                vector = groups[(kind, axes, rad)]
                for j, pv in even_options(pk, tuple(raw_pax)):
                    vector[j] += value * rf * scale * ev * pv
        outputs = [np.zeros((11, 32, 128), np.complex128) for _ in high]
        for (kind, axes, rad), vector in groups.items():
            for beta in range(16):
                new = 15 - beta
                if new in rad:
                    continue
                triple = tuple(sorted((*rad, new)))
                if triple not in relevant:
                    continue
                sign = (-1) ** sum(new > old for old in rad)
                for block, functional in enumerate(ell):
                    if triple not in functional:
                        continue
                    scalar = -phase[beta] * sign * functional[triple]
                    for axis, matrix in enumerate(projected(kind, axes)):
                        if np.any(matrix[:, beta]):
                            outputs[block][axis] += scalar * np.outer(matrix[:, beta], vector)
        channels = []
        for output, x, rows in zip(outputs, bases, selected):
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
    assert len(columns) == 25
    old = json.loads(OLD.read_text())['blocks']
    source_high = json.loads(SOURCE_RADICAL.read_text())['irreps']
    multipliers = [77, -165, 231, 55]
    combination = [0] * 25
    offsets = [0, 6, 11, 16, 23]
    for multiplier, block in zip(multipliers, old):
        weight = tuple(block['weight_doubled'])
        irrep = next(i for i, x in enumerate(source_high)
                     if tuple(x['highest_weight']) == weight)
        combination[offsets[irrep] + block['source_highest_basis_index']] = multiplier
    zero_tail = []
    for channel in range(5):
        reconstructed = [sum(Fraction(c) * Fraction(
            columns[j][channel]['numerator'][r],
            columns[j][channel]['denominator'])
            for j, c in enumerate(combination))
            for r in range(len(columns[0][channel]['numerator']))]
        assert all(value == 0 for value in reconstructed)
        zero_tail.append(len(reconstructed))
    assert sum(zero_tail) == 38
    report = {
        'schema': 'coupled-vector-320-full-scalar-wedge-k4-k5-v1',
        'passed': True,
        'shape': [38, 25],
        'source_column_coordinates_by_radical_type': columns,
        'all_full_tensor_target_basis_residuals_zero': True,
        'archived_finite_section_zero_tail_replay': combination,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, SOURCE_RADICAL, RADICAL, TARGET, FORM, KNOWN, OLD, INDEX,
                          *(ROOT / shard['payload_path'] for shard in source_report['shards']),
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        'boundary': 'Complete radical wedge scalar block from degree four to five in pinned highest bases. The archived finite-section grade-five zero tail is replayed. Remaining bands, common integral lattice, Fhat readout and odd16 block remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(columns), 'target_rows': 38}))


if __name__ == '__main__':
    main()
