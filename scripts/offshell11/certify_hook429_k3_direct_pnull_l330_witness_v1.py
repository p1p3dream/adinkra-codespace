#!/usr/bin/env python3
"""Direct integer physical-frame L330 witness on one k3 radical triple."""

import collections
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k1_active_factor_v1 import (
    derivative_matrix as odd_to_even, physical_source_map)
from certify_hook429_k2_active_factor_v1 import derivative_matrix as even_to_odd

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k3_v1.json'
NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
REJECTED = BASE / 'hook429_k3_pnull_probe_frame_rejection_v1.json'
OUT = BASE / 'hook429_k3_direct_pnull_l330_witness_v1.json'
RADICAL = (9, 14, 15)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(value):
    z = complex(value)
    assert z.real == int(z.real) and z.imag == int(z.imag)
    return int(z.real), int(z.imag)


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def main():
    source_report, normal, heads, rejected = [json.loads(path.read_text())
        for path in (SOURCE, NORMAL, HEADS, REJECTED)]
    assert all(row['passed'] for row in (source_report, normal, heads, rejected))
    source_path = ROOT / source_report['payload_path']
    assert sha(source_path) == source_report['payload_sha256']
    source = json.loads(gzip.decompress(source_path.read_bytes()))['blocks']
    head = heads['old_projection_rank_five_primitive_active_null_sections'][1]
    scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    p_sources = [(col, Fraction(real, scales[col]))
                 for col, real, imaginary in head['old_coefficients']
                 if col in (21, 25) and imaginary == 0]
    assert p_sources == [(21, 2), (25, -2)]
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    mapping, reconstruct = physical_source_map()
    assert np.array_equal(mapping, np.rint(mapping.real) +
                          1j * np.rint(mapping.imag))
    options = {(v, a): [(j, pair(z)) for j, z in enumerate(mapping[v, a]) if z]
               for v in range(9) for a in range(16)}
    groups = collections.defaultdict(lambda: [0, 0])
    filtered = 0
    for col, coefficient in p_sources:
        for kind, raw_axes, vector, spin, radical, value in source[
                col - 20]['primitive_coefficients']:
            if tuple(radical) != RADICAL:
                continue
            filtered += 1
            assert kind == 'form' and raw_axes[-1] == 9
            scalar = pair(coefficient * value *
                          phase[RADICAL[0]] * phase[RADICAL[1]] *
                          phase[RADICAL[2]])
            for external, exterior in source_frame.exterior_numerators(
                    'form', tuple(raw_axes)).items():
                factor = mul(scalar, pair(exterior))
                for source_physical, physical_value in options[vector, spin]:
                    term = mul(factor, physical_value)
                    groups[external, source_physical][0] += term[0]
                    groups[external, source_physical][1] += term[1]
    full_groups = {key: tuple(value) for key, value in groups.items()
                   if value != [0, 0]}
    externals = {key[0] for key in full_groups}
    groups = {}
    for external in externals:
        full = np.array([complex(*full_groups.get((external, j), (0, 0)))
                         for j in range(144)], dtype=np.complex128)
        free = full[:128]
        assert np.array_equal(reconstruct @ free, full)
        for j, value in enumerate(free):
            if value:
                groups[external, j] = pair(value)
    assert filtered > 0 and groups
    odd = odd_to_even()
    even = even_to_odd()
    odd_edges = {(beta, source_physical): [
        (int(target), pair(odd[beta, source_physical, target]))
        for target in np.flatnonzero(odd[beta, source_physical])]
        for beta in range(32) for source_physical in range(128)}
    even_edges = {(alpha, middle): [
        (int(target), pair(even[alpha, middle, target]))
        for target in np.flatnonzero(even[alpha, middle])]
        for alpha in range(32) for middle in range(128)}
    _, charge, gamma, metric, _ = operator.frame()
    b_cache = {}

    def b_edges(external):
        if external not in b_cache:
            bilinear, _ = operator.jet.matrices(gamma, charge, metric, external)
            assert np.array_equal(bilinear.T, -bilinear)
            b_cache[external] = [
                (alpha, beta, pair(bilinear[alpha, beta]))
                for alpha in range(32) for beta in range(alpha + 1, 32)
                if bilinear[alpha, beta]]
        return b_cache[external]

    def action(source_groups):
        output = collections.defaultdict(lambda: [0, 0])
        contributions = 0
        for (external, source_physical), coefficient in source_groups.items():
            for alpha, beta, bilinear in b_edges(external):
                for middle, first in odd_edges[beta, source_physical]:
                    partial = mul(coefficient, mul(bilinear, first))
                    for target, second in even_edges[alpha, middle]:
                        term = mul(partial, second)
                        output[target][0] += term[0]
                        output[target][1] += term[1]
                        contributions += 1
        return {target: tuple(value) for target, value in output.items()
                if value != [0, 0]}, contributions

    output, contributions = action(groups)
    expected = {0: (-7134511104, 0), 1: (0, 7134511104),
                16: (0, -7134511104), 17: (-7134511104, 0)}
    assert output == expected
    first_key = next(iter(groups))
    mutated = dict(groups)
    mutated[first_key] = (groups[first_key][0] + 1, groups[first_key][1])
    assert action(mutated)[0] != output
    report = {
        'schema': 'hook429_k3_direct_pnull_l330_witness_v1',
        'passed': True,
        'radical_triple': list(RADICAL),
        'normalized_old_pnull_source': [[col, int(coefficient)]
                                        for col, coefficient in p_sources],
        'primitive_records_filtered': filtered,
        'physical_source_groups_nonzero': len(groups),
        'integer_gaussian_contributions': contributions,
        'exact_raw_l330_physical_odd_output': [
            [target, *value] for target, value in sorted(output.items())],
        'one_source_coefficient_mutation_detected': True,
        'proof': 'The displayed mixed head has unit-highest old p-null coefficients 14 and -14 on columns 21 and 25, whose primitive source scales are both 7. Their exact scalar source records on radical triple (9,14,15) are transported through the external four-form frame and the signed abstract spinor phase. The complete 144-cell physical vector-spinor source is first assembled, checked against the gamma-traceless 128 reconstruction, and then restricted to its first 128 free cells. The independent pinned odd-to-even and even-to-odd active derivative matrices evaluate the complete C Gamma4 two-D action with Python integer Gaussian accumulation. Four physical odd output cells survive; a source mutation changes them. The previously used archived-intertwiner p-null adapter is not used.',
        'boundary': 'A correct-frame, one-radical-triple nonzero raw L330 witness. The full N3 tensor and scalar14 Fhat covector are not computed. The n-null k3 source acts in radical degree five at s=0 and cannot cancel this degree-three triple, but this does not establish a nonzero intrinsic image, C_sigma membership, a complete regular identity, gauge descent or irreducibility.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, source_path, NORMAL, HEADS, REJECTED,
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__),
                          Path(physical_source_map.__code__.co_filename).resolve(),
                          Path(odd_to_even.__code__.co_filename).resolve(),
                          Path(even_to_odd.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'source_groups': len(groups),
                      'contributions': contributions,
                      'output': report['exact_raw_l330_physical_odd_output']}))


if __name__ == '__main__':
    main()
