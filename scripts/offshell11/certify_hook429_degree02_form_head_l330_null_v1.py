#!/usr/bin/env python3
"""Exact active-active L330 witness for the degree-two four-form head."""

import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import p06_grade24_h3_type768_highest_gate as spinor
from certify_hook429_k2_active_factor_v1 import physical_even_options, derivative_matrix as even_to_odd
from certify_hook429_k1_active_factor_v1 import derivative_matrix as odd_to_even


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SECTION = BASE / 'hook429_degree02_form_leading_section_v1.json'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k2_v1.json'
FRAME = OLD / 'coupled_vector_320_transverse_form_frame_join_v1.json'
NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
OUT = BASE / 'hook429_degree02_form_head_l330_null_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(value):
    value = complex(value)
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def main():
    section = json.loads(SECTION.read_text())
    source = json.loads(SOURCE.read_text())
    frame = json.loads(FRAME.read_text())
    normal = json.loads(NORMAL.read_text())
    assert all(x['passed'] for x in (section, source, frame, normal))
    combo = dict(section['old_fourform_degree2_primitive_combination'])
    assert combo == {7: 22, 13: -42, 14: -7, 16: -11}
    assert all(normal['primitive_source_scales_k0_k4'][j][
        'primitive_to_unit_highest_numerator'] == -2 for j in combo)
    options = physical_even_options(frame)
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    radical_pair = (0, 15)
    all_groups = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    selected_groups_by_column = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    contributing_primitive_records = 0
    for col, coefficient in combo.items():
        for kind, axes, physical_kind, physical_axes, radical, value in source[
                'blocks'][col - 7]['primitive_coefficients']:
            rad = tuple(radical)
            assert kind == 'form'
            if rad == radical_pair:
                contributing_primitive_records += 1
            physical_scale = 2 if physical_kind == '44' else 1
            first = pair(coefficient * value * phase[radical[0]] *
                         phase[radical[1]] * physical_scale)
            for external, external_value in source_frame.exterior_numerators(
                    'form', tuple(axes)).items():
                for physical, physical_value in options(
                        physical_kind, tuple(physical_axes)):
                    z = mul(first, mul(pair(external_value), pair(physical_value)))
                    all_groups[rad][(external, physical)][0] += z[0]
                    all_groups[rad][(external, physical)][1] += z[1]
                    if rad == radical_pair:
                        selected_groups_by_column[col][(external, physical)][0] += z[0]
                        selected_groups_by_column[col][(external, physical)][1] += z[1]
    all_groups = {rad: {key: tuple(value) for key, value in groups.items()
                        if value != [0, 0]}
                  for rad, groups in all_groups.items()}
    assert len(all_groups) == 120
    groups = all_groups[radical_pair]
    assert len(groups) == 704
    even, odd = even_to_odd(), odd_to_even()
    even_edges = {(beta, source): [(int(target), pair(even[beta, source, target]))
                                   for target in np.flatnonzero(even[beta, source])]
                  for beta in range(32) for source in range(128)}
    odd_edges = {(alpha, source): [(int(target), pair(odd[alpha, source, target]))
                                  for target in np.flatnonzero(odd[alpha, source])]
                 for alpha in range(32) for source in range(128)}
    _, c, gamma, metric, _ = operator.frame()
    b_cache = {}

    def b_edges(axes):
        if axes not in b_cache:
            b, _ = operator.jet.matrices(gamma, c, metric, axes)
            assert np.array_equal(b.T, -b)
            b_cache[axes] = [(alpha, beta, pair(b[alpha, beta]))
                             for alpha in range(32)
                             for beta in range(alpha + 1, 32)
                             if b[alpha, beta]]
        return b_cache[axes]

    def action(values):
        output = defaultdict(lambda: [0, 0])
        contributions = 0
        for (axes, physical), coefficient in values.items():
            for alpha, beta, b in b_edges(axes):
                for middle, first in even_edges[beta, physical]:
                    partial = mul(coefficient, mul(b, first))
                    for target, second in odd_edges[alpha, middle]:
                        z = mul(partial, second)
                        output[target][0] += z[0]
                        output[target][1] += z[1]
                        contributions += 1
        return {key: tuple(value) for key, value in output.items()
                if value != [0, 0]}, contributions

    output, contributions = action(groups)
    assert contributions == 341760
    assert output == {j: (0, 50243567616) for j in (50, 97, 120, 127)}
    column_outputs = {}
    for col in combo:
        values = {key: tuple(z) for key, z in
                  selected_groups_by_column[col].items() if z != [0, 0]}
        column_outputs[col] = action(values)[0]
    assert {j: tuple(sum(column_outputs[col].get(j, (0, 0))[k] for col in combo)
                     for k in (0, 1)) for j in output} == output
    first_key = next(iter(groups))
    mutated = dict(groups)
    mutated[first_key] = (mutated[first_key][0] + 1, mutated[first_key][1])
    changed, _ = action(mutated)
    assert changed != output
    full_output = {}
    full_contributions = 0
    for rad, source_groups in sorted(all_groups.items()):
        result, count = action(source_groups)
        full_contributions += count
        for physical, value in result.items():
            full_output[(rad[0], rad[1], physical)] = value
    assert all(full_output[(radical_pair[0], radical_pair[1], physical)] == value
               for physical, value in output.items())
    assert full_contributions >= contributions
    assert len(full_output) == 672
    assert all(44 <= physical < 128 for _, _, physical in full_output)
    content = math.gcd(*(value for pair in full_output.values() for value in pair))
    assert content == 50243567616
    assert all((real // content, imag // content) in
               ((1, 0), (-1, 0), (0, 1), (0, -1))
               for real, imag in full_output.values())
    report = {
        'schema': 'hook429_degree02_form_head_l330_null_v1', 'passed': True,
        'selected_radical_pair': list(radical_pair),
        'old_fourform_normalized_combination': [[j, z] for j, z in combo.items()],
        'physical_source_scale_relative_to_normalized_combination': -2,
        'primitive_source_records_selected': contributing_primitive_records,
        'nonzero_physical_source_groups': len(groups),
        'exact_integer_contributions': contributions,
        'active_active_L330_output_for_minus_two_scaled_source': [
            [j, *z] for j, z in sorted(output.items())],
        'selected_radical_pair_output_by_old_column': {
            str(col): [[j, *z] for j, z in sorted(values.items())]
            for col, values in column_outputs.items()},
        'full_radical_pair_count': len(all_groups),
        'full_exact_integer_contributions': full_contributions,
        'full_active_active_L330_support': len(full_output),
        'full_active_active_L330_physical_band': '84-only',
        'full_active_active_L330_integer_content': content,
        'full_active_active_L330_primitive_coefficient_set': [
            [-1, 0], [0, -1], [0, 1], [1, 0]],
        'full_active_active_L330_output_for_minus_two_scaled_source': [
            [a, b, physical, *value] for (a, b, physical), value in sorted(full_output.items())],
        'mutated_first_group_changes_output': True,
        'proof': 'The complete radical-degree-two active-active two-D L330 output of the exact old four-form head is reconstructed after exact physical-frame conversion with Python integer Gaussian arithmetic. The selected radical pair has four nonzero physical even coordinates. This is a raw L330 symbol, not its Fhat image.',
        'boundary': 'Complete radical-degree-two active-active L330 null symbol of the focused regular mixed identity. Fhat(0) kills it; generic and intrinsic s-adic Fhat images, C_sigma membership, gauge/charge descent and irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (SECTION, SOURCE, FRAME, NORMAL,
                          Path(operator.__file__), Path(source_frame.__file__),
                          Path(spinor.__file__),
                          Path(physical_even_options.__code__.co_filename).resolve(),
                          Path(even_to_odd.__code__.co_filename).resolve(),
                          Path(odd_to_even.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'source_groups': len(groups), 'contributions': contributions,
                      'full_support': len(full_output),
                      'full_contributions': full_contributions,
                      'output': report['active_active_L330_output_for_minus_two_scaled_source']}))


if __name__ == '__main__':
    main()
