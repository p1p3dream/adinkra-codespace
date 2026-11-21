#!/usr/bin/env python3
"""Direct physical-frame scalar14 F-B-F pivot coordinates of the k3 head."""

import collections
import gzip
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from certify_hook429_k1_active_factor_v1 import derivative_matrix as odd_to_even, physical_source_map
from certify_hook429_k2_active_factor_v1 import derivative_matrix as even_to_odd

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k3_v1.json'
NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
WITNESS = BASE / 'hook429_k3_direct_pnull_l330_witness_v1.json'
QN = ROOT / 'results/constrained_construction_scalar14_qn_v1/normal.json.bin'
IMAGE = ROOT / 'results/constrained_construction_scalar14_image_generator_v1/normal.json'
OUT = BASE / 'hook429_k3_direct_scalar14_pivots_v1.json'
TARGETS = ((128, 44, 137), (128, 44, 152), (128, 44, 175),
           (137, 44, 128), (136, 44, 129), (136, 45, 128),
           (129, 127, 128))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(z):
    z = complex(z)
    assert z.real == int(z.real) and z.imag == int(z.imag)
    return int(z.real), int(z.imag)


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def main():
    source_report, normal, heads, witness = [json.loads(p.read_text())
        for p in (SOURCE, NORMAL, HEADS, WITNESS)]
    assert all(d['passed'] for d in (source_report, normal, heads, witness))
    payload = ROOT / source_report['payload_path']
    assert sha(payload) == source_report['payload_sha256']
    blocks = json.loads(gzip.decompress(payload.read_bytes()))['blocks']
    head = heads['old_projection_rank_five_primitive_active_null_sections'][1]
    scales = {r['source_column']: Fraction(r['primitive_to_unit_highest_numerator'],
        r['primitive_to_unit_highest_denominator']) for r in normal['primitive_source_scales_k0_k4']}
    coeffs = {col: Fraction(real, scales[col]) for col, real, imag in
              head['old_coefficients'] if col in (21, 25) and imag == 0}
    assert coeffs == {21: 2, 25: -2}
    rows, cols = cd.read_join()
    radial = {}
    for target in TARGETS:
        rr, rc = rows[target[1]], cols[target[2]]
        weights = {}
        for triple in itertools.combinations(range(16), 3):
            value = (0, 0)
            for state, right in rc.items():
                for output, factor in cd.radial_w3(*triple, state).items():
                    if output in rr:
                        x = mul(mul(rr[output], right), (factor, 0))
                        value = value[0] + x[0], value[1] + x[1]
            if value != (0, 0):
                weights[triple] = value
        radial[target] = weights
    needed = set().union(*(set(x) for x in radial.values()))
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    mapping, reconstruct = physical_source_map()
    assert np.array_equal(mapping, np.rint(mapping.real) + 1j * np.rint(mapping.imag))
    options = {(v, a): [(j, pair(z)) for j, z in enumerate(mapping[v, a]) if z]
               for v in range(9) for a in range(16)}
    groups = collections.defaultdict(lambda: [0, 0])
    records = 0
    for col, coefficient in coeffs.items():
        for kind, axes, vector, spin, triple, value in blocks[col - 20]['primitive_coefficients']:
            triple = tuple(triple)
            if triple not in needed:
                continue
            records += 1
            assert kind == 'form' and axes[-1] == 9
            scalar = pair(coefficient * value * phase[triple[0]] *
                          phase[triple[1]] * phase[triple[2]])
            for external, exterior in source_frame.exterior_numerators('form', tuple(axes)).items():
                base = mul(scalar, pair(exterior))
                for j, v in options[vector, spin]:
                    x = mul(base, v)
                    g = groups[triple, external, j]
                    g[0] += x[0]
                    g[1] += x[1]
    full_groups = {k: tuple(v) for k, v in groups.items() if v != [0, 0]}
    assert max(abs(x) for z in full_groups.values() for x in z) < 2**45
    contexts = {(triple, ext) for triple, ext, j in full_groups}
    free_groups = collections.defaultdict(list)
    for triple, external in contexts:
        full = np.array([complex(*full_groups.get((triple, external, j), (0, 0)))
                         for j in range(144)], dtype=np.complex128)
        free = full[:128]
        assert np.array_equal(reconstruct @ free, full)
        for j, z in enumerate(free):
            if z:
                free_groups[triple].append((external, j, pair(z)))
    odd, even = odd_to_even(), even_to_odd()
    _, charge, gamma, metric, _ = operator.frame()
    external_set = {external for g in free_groups.values() for external, j, z in g}
    kernels = {}
    active_targets = {t[0] - 128 for t in TARGETS}
    for external in external_set:
        bilinear, _ = operator.jet.matrices(gamma, charge, metric, external)
        kernel = {a: np.zeros(128, dtype=np.complex128) for a in active_targets}
        for alpha in range(32):
            for beta in range(alpha + 1, 32):
                b = bilinear[alpha, beta]
                if b:
                    for a in active_targets:
                        kernel[a] += b * (odd[beta] @ even[alpha, :, a])
        for a, vector in kernel.items():
            assert max(abs(z) for z in vector) < 2**20
            assert np.array_equal(vector, np.rint(vector.real) + 1j * np.rint(vector.imag))
            kernels[a, external] = [pair(z) for z in vector]
    values = {}
    for triple, items in free_groups.items():
        for a in active_targets:
            acc = (0, 0)
            for external, j, z in items:
                x = mul(z, kernels[a, external][j])
                acc = acc[0] + x[0], acc[1] + x[1]
            values[a, triple] = acc
    assert values[0, (9, 14, 15)] == (-7134511104, 0)
    coordinates = {}
    for target in TARGETS:
        acc = (0, 0)
        for triple, w in radial[target].items():
            x = mul(values.get((target[0] - 128, triple), (0, 0)), w)
            acc = acc[0] + x[0], acc[1] + x[1]
        coordinates[str(target)] = list(acc)
    qn = QN.read_bytes()
    assert qn[:8] == b'SC14QN01'
    sizes = [85184, 310464, 592704, 720896, 1376256, 1376256]
    offset = 7032 + 4 * sum(sizes[:4])
    mode4 = memoryview(qn)[offset:offset + 4 * sizes[4]].cast('i')
    mode5 = memoryview(qn)[offset + 4 * sizes[4]:
                           offset + 4 * (sizes[4] + sizes[5])].cast('i')
    join = cd.JOIN.read_bytes()
    i18_offset = 8 + 168 + 1024 * 16 + 2 * 65536 * 16 + 65536 * 4
    i18 = memoryview(join)[i18_offset:i18_offset + 65536 * 4].cast('i')
    basis_rows = []
    for a, physical_b, c in TARGETS:
        b, k = physical_b - 44, c - 128
        basis_rows.append([Fraction(sum(i18[a * 256 + 128 + x] *
            mode[(b * 128 + x) * 128 + k] for x in range(128)), 18)
            for mode in (mode4, mode5)])
    determinant = basis_rows[0][0] * basis_rows[1][1] - \
                  basis_rows[0][1] * basis_rows[1][0]
    assert determinant != 0
    y = [Fraction(coordinates[str(t)][1]) for t in TARGETS]
    assert all(coordinates[str(t)][0] == 0 for t in TARGETS)
    c10 = (y[0] * basis_rows[1][1] - basis_rows[0][1] * y[1]) / determinant
    c11 = (basis_rows[0][0] * y[1] - y[0] * basis_rows[1][0]) / determinant
    assert all(row[0] * c10 + row[1] * c11 == value
               for row, value in zip(basis_rows, y))
    assert c10.denominator == c11.denominator == 1
    image = json.loads(IMAGE.read_text())
    assert image['passed']
    v3 = next(x for x in image['degree_projections'] if x['degree'] == 3)
    assert v3['v_num'][10] == -48 and v3['v_num'][11] == 468
    scalar_image = (v3['v_num'][10] * c10 + v3['v_num'][11] * c11) / v3['v_den']
    assert scalar_image == -599298932736
    report = {'schema': 'hook429_k3_direct_scalar14_pivots_v1', 'passed': True,
              'targets': [list(t) for t in TARGETS],
              'radical_triples_needed': len(needed), 'records_filtered': records,
              'physical_source_contexts': len(contexts),
              'source_groups': sum(len(v) for v in free_groups.values()),
              'pnull_coordinates': coordinates,
              'scalar14_basis10_11_rows': [[[z.numerator, z.denominator]
                    for z in row] for row in basis_rows],
              'scalar14_pivot_determinant': [determinant.numerator, determinant.denominator],
              'scalar14_coordinates10_11_imaginary': [int(c10), int(c11)],
              'off_pivot_checks': len(TARGETS) - 2,
              'degree3_Fhat_v_covector_num': [v3['v_num'][10], v3['v_num'][11]],
              'degree3_Fhat_v_covector_den': v3['v_den'],
              'degree3_Fhat_v_pairing_imaginary': int(scalar_image),
              'one_triple_replay': list(values[0, (9, 14, 15)]),
              'boundary': 'Seven correctly transported physical scalar coordinates and the exact rank-two F-B-F scalar14 pivot give a nonzero degree-three Fhat v-covector pairing, using Spin9-equivariance of the scalar source and operator. This is a necessary leading-symbol scalar image, not componentwise C_sigma source membership, a full regular lift, gauge descent, physical quotient or irreducibility.',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                  (SOURCE, payload, NORMAL, HEADS, WITNESS, cd.JOIN, QN, IMAGE,
                   Path(operator.__file__), Path(source_frame.__file__),
                   Path(spinor.__file__), Path(__file__))}}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'sha256': sha(OUT), **coordinates, 'triples': len(needed)}))


if __name__ == '__main__':
    main()
