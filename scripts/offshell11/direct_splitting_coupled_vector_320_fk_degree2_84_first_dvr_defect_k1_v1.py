#!/usr/bin/env python3
"""First s-derivative of the finite null section in radical degree one."""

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
KERNEL = BASE / 'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json'
FORM = BASE / 'coupled_vector_320_transverse_form_frame_join_v1.json'
TARGET = BASE / 'coupled_vector_320_target_projected_spinor_frame_v1.json'
FACTOR = BASE / 'coupled_vector_320_fk_n1_highest_block_v2.json'
SPLIT = BASE / 'coupled_vector_320_fk_dvr_gram_split_v1.json'
RULE = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'
CHARGE = BASE / 'coupled_vector_320_fk_radical_charge_split_v1.json'
SECTION = BASE / 'coupled_vector_320_fk_finite_null_scalar_section_v1.json'
OUT = BASE / 'coupled_vector_320_fk_degree2_84_first_dvr_defect_k1_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix):
    a = [[Fraction(int(x)) for x in row] for row in matrix]
    r = 0
    for j in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        z = a[r][j]
        a[r] = [x / z for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][j]:
                z = a[i][j]
                a[i] = [x - z * y for x, y in zip(a[i], a[r])]
        r += 1
    return r


def solve_unique(matrix, rhs):
    a = [[Fraction(int(x)) for x in row] + [Fraction(int(y))]
         for row, y in zip(matrix, rhs)]
    pivots = []
    for j in range(len(matrix[0])):
        r = len(pivots)
        pivot = next((i for i in range(r, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        z = a[r][j]
        a[r] = [x / z for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][j]:
                z = a[i][j]
                a[i] = [x - z * y for x, y in zip(a[i], a[r])]
        pivots.append(j)
    assert len(pivots) == len(matrix[0])
    assert all(any(row[:-1]) or not row[-1] for row in a)
    solution = [Fraction(0)] * len(matrix[0])
    for i, j in enumerate(pivots):
        solution[j] = a[i][-1]
    assert all(sum(Fraction(x) * y for x, y in zip(row, solution)) == z
               for row, z in zip(matrix, rhs))
    return solution


def main():
    assert all(json.loads(p.read_text())['passed'] for p in
               (KERNEL, FORM, TARGET, FACTOR, SPLIT, RULE, CHARGE, SECTION))
    blocks = json.loads(KERNEL.read_text())['blocks'][1:]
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
            matrix = (2 * np.outer(n[i], n[i]) if i == j else
                      np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
            options = ([(k, matrix[k, k]) for k in range(8) if matrix[k, k]] +
                       [(8 + k, matrix[a, b]) for k, (a, b) in enumerate(pairs)
                        if matrix[a, b]])
        scale = 1 if (kind, pk) == ('form', '84') else (2 if (kind, pk) == ('form', '44')
                else 8 if pk == '84' else 16)
        return [(i, scale * z) for i, z in options]

    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    assert phase[15] == 1
    metric16 = np.fliplr(np.diag(phase))
    assert np.array_equal(metric16, metric16.T)
    for root in range(4):
        raising = np.zeros((16, 16), dtype=np.int64)
        for a in range(16):
            b = spinor.spin_raise(a, root)
            if b is not None:
                raising[b, a] = 1
        assert np.array_equal(raising.T @ metric16 + metric16 @ raising,
                              np.zeros((16, 16), dtype=np.int64))
    g, c, gamma, metric, dual = operator.frame()
    assert np.array_equal((-c @ g[6])[:16, :16], -metric16)
    assert not np.any((-c @ g[1])[:16, :16])
    projected = {}
    groups = collections.defaultdict(lambda: np.zeros(128, np.complex128))
    primitive_terms = 0
    for multiplier, block in zip((4, -21), blocks):
        for kind, raw_axes, pk, raw_pax, raw_rad, value in block['primitive_coefficients']:
            rad = tuple(raw_rad)
            if 15 not in rad:
                continue
            primitive_terms += 1
            other = rad[0] if rad[1] == 15 else rad[1]
            # The abstract spinor invariant metric is anti-diagonal:
            # B[i,j]=phase[i] delta(j,15-i). D_beta wedges label 15-beta
            # but its s-linear Clifford contraction removes label beta.
            beta = other
            contraction_sign = (-1) ** rad.index(other)
            coefficient = (multiplier * value * phase[rad[0]] * phase[rad[1]]
                           * contraction_sign)
            axes = tuple(raw_axes)
            for ext, ext_value in source_frame.exterior_numerators(kind, axes).items():
                vector = groups[(kind, ext, beta)]
                for physical, physical_value in even_options(kind, pk, tuple(raw_pax)):
                    vector[physical] += coefficient * ext_value * physical_value
    result = np.zeros((11, 32, 128), np.complex128)
    for (kind, axes, beta), vector in groups.items():
        key = (kind, axes)
        if key not in projected:
            if kind == 'form':
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), np.complex128) for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            projected[key], _ = operator.jet.project(raw, dual, metric)
        for axis, matrix in enumerate(projected[key]):
            if np.any(matrix[:, beta]):
                result[axis] += np.outer(matrix[:, beta], vector)
    target = json.loads(TARGET.read_text())['lines']
    rows = result.size
    t = np.zeros((rows, len(target)), np.complex128)
    for j, line in enumerate(target):
        for axis, alpha, physical, real, imag in line['records']:
            t[(axis * 32 + alpha) * 128 + physical, j] += complex(real, imag)
    selected = []
    for row in range(rows):
        if np.any(t[row]) and np.linalg.matrix_rank(t[selected + [row]]) > len(selected):
            selected.append(row)
            if len(selected) == len(target):
                break
    assert len(selected) == 8
    numeric = np.linalg.solve(t[selected], result.reshape(-1)[selected])
    real = [Fraction(float(z.real)).limit_denominator(1 << 20) for z in numeric]
    imag = [Fraction(float(z.imag)).limit_denominator(1 << 20) for z in numeric]
    from math import lcm
    den = lcm(*(x.denominator for x in real + imag))
    numerators = np.array([complex(int(r * den), int(i * den))
                           for r, i in zip(real, imag)])
    if not np.array_equal(t @ numerators, den * result.reshape(-1)):
        residual = t @ numerators - den * result.reshape(-1)
        raise AssertionError(('target reconstruction mismatch',
                              int(np.count_nonzero(residual)),
                              float(np.max(np.abs(residual))),
                              [(int(i), complex(residual[i])) for i in
                               np.flatnonzero(residual)[:8]],
                              [complex(x) for x in numerators], den))
    assert all(z.imag == 0 for z in numerators)
    coords = [int(z.real) for z in numerators]
    factor = json.loads(FACTOR.read_text())
    active = [[imag for real, imag in row] for row in factor['coefficient_numerators']]
    assert all(real == 0 for row in factor['coefficient_numerators'] for real, _ in row)
    n0_residual = [0, 0, -24, 0, 0, 0, 4, 0]
    augmented = [row + [n0_residual[i]] for i, row in enumerate(active)]
    base_rank = rank(augmented)
    joined_rank = rank([row + [coords[i]] for i, row in enumerate(augmented)])
    source_correction = solve_unique(active, coords) if rank(active) == joined_rank else None
    assert source_correction == [Fraction(-11, 384), Fraction(0), Fraction(0),
                                 Fraction(-11, 128), Fraction(0)]
    assert all(Fraction(coords[i]) - sum(Fraction(x) * y for x, y in
               zip(active[i], source_correction)) == 0 for i in range(8))
    report = {
        'schema': 'coupled-vector-320-fk-degree2-84-first-dvr-defect-k1-v1',
        'passed': True,
        'first_s_defect_radical_degree': 1,
        'leading_section': '4*K84a-21*K84b',
        'primitive_terms_with_radical_label_15': primitive_terms,
        'physical_tensor_groups': len(groups),
        'full_target_nonzero_cells': int(np.count_nonzero(result)),
        'target_basis_reconstruction_residual_nonzero': 0,
        'target_highest_coordinates_numerator': coords,
        'target_highest_coordinates_denominator': den,
        'first_order_correction_image_rank_with_n0_kernel': base_rank,
        'augmented_rank_with_first_s_defect': joined_rank,
        'first_order_k1_gate_passes': base_rank == joined_rank,
        'active_factor_preimage_of_defect': [str(x) for x in source_correction]
        if source_correction is not None else None,
        'first_order_degree1_scalar_correction': '-i*(11/384*source_scalar_n1[0]+11/128*source_scalar_n1[3])',
        'degree1_highest_residual_after_correction_zero': True,
        'spin9_invariant_abstract_radical_metric': 'B[i,j]=phase[i]*delta(j,15-i); checked against all four simple raising operators',
        'contraction_rule': 'The s-linear piece of canonical D_beta removes formal radical label beta with coefficient +1 before source PBW phases; the null wedge piece inserts label 15-beta with coefficient -phase[beta]. This is fixed by the direct canonical half-Gram derivative H1[0:16,0:16]=-B.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (KERNEL, FORM, TARGET, FACTOR, SPLIT, RULE, CHARGE,
                          SECTION, Path(source_frame.__file__),
                          Path(operator.__file__), Path(__file__))},
        'boundary': 'Only the first s-defect in radical degree one from the degree-two leader. Even a passing rank does not certify the coupled first-order DVR lift: degrees two and three, affine correction compatibility, and the complete regular-source lattice remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': [base_rank, joined_rank], 'coordinates': coords,
                      'denominator': den}))


if __name__ == '__main__':
    main()
