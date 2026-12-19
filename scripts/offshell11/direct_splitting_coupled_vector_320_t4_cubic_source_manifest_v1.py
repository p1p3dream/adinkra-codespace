#!/usr/bin/env python3
"""Normalize all four certified cubic source coefficients to literal U2 units."""

import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_cubic_source_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name, bindings):
    path = BASE/name
    item = json.loads(path.read_text())
    assert item['passed']
    bindings.append(path)
    return item


def add(out, label, value):
    out[tuple(label)] += value


def main():
    assert not OUT.exists()
    bindings = [Path(__file__)]
    polynomial = read('coupled_vector_320_transverse_third_polynomial_binder_v2.json', bindings)
    assert polynomial['third_order_full_residual_keys'] == {'s0': 0, 's1': 0, 's2': 0, 's3': 0} or all(
        value == 0 for value in polynomial['third_order_full_residual_keys'].values())
    coefficients = {j: defaultdict(Fraction) for j in range(4)}

    fixed = read('coupled_vector_320_theta2_third_old_theta8_selected_exact_v1.json', bindings)
    fixed_full = read('coupled_vector_320_theta2_third_full_forward_v1.json', bindings)
    assert fixed_full['nonzero_full_residual_keys'] == 0
    for _, k, branch, copy, numerator, denominator, _ in fixed['nonzero_old_theta8_correction_terms']:
        add(coefficients[0], ('old', k, branch, copy), Fraction(numerator, 55*denominator))

    for power, delta_name, second_name, vector_name in (
        (1, 'coupled_vector_320_transverse_third_s1_grade45_joint_delta_v1.json',
         None, 'coupled_vector_320_transverse_third_s1_grade345_vector_joint_exact_v1.json'),
        (2, 'coupled_vector_320_transverse_third_s2_grade23_joint_delta_v1.json',
         'coupled_vector_320_transverse_third_s2_grade123_joint_old_screen_v1.json',
         'coupled_vector_320_transverse_third_s2_grade234_vector_joint_exact_v1.json')):
        selected = read(f'coupled_vector_320_transverse_third_s{power}_old_plus_vector9_k4scalar_selected_screen_v1.json', bindings)
        delta = read(delta_name, bindings)
        second = read(second_name, bindings) if second_name else None
        vector = read(vector_name, bindings)
        binder = read(f'coupled_vector_320_transverse_third_s{power}_full_binder_v{2 if power == 1 else 1}.json', bindings)
        assert binder['full_nonzero_residual_keys_by_grade'] == {
            str(g): 0 for g in (range(6) if power == 1 else range(1, 7))}
        selected_scale = math.lcm(*(term['denominator'] for term in selected['terms']))
        delta_scale = math.lcm(*(term[-1] for term in delta['exact_terms']))
        baseline_scale = selected_scale*delta_scale
        baseline_path = BASE/(
            'coupled_vector_320_transverse_third_s1_full_grade4_with_delta_spill_v3.json'
            if power == 1 else
            'coupled_vector_320_transverse_third_s2_full_grade3_with_two_deltas_spill_v4.json')
        baseline_receipt = json.loads(baseline_path.read_text())
        bindings.append(baseline_path)
        assert baseline_receipt['integer_scale_relative_to_selected_defect'] == baseline_scale
        for term in selected['terms']:
            add(coefficients[power], term['label'],
                Fraction(term['numerator'], term['denominator']*7260))
        for k, branch, copy, numerator, denominator in delta['exact_terms']:
            add(coefficients[power], ('old', k, branch, copy),
                Fraction(numerator, denominator*selected_scale*7260))
        if second is not None:
            assert all(term[-1] == 1 for term in second['exact_terms'])
            for k, branch, copy, numerator, denominator in second['exact_terms']:
                add(coefficients[power], ('old', k, branch, copy),
                    Fraction(numerator, denominator*baseline_scale*7260))
        for *label, numerator, denominator in vector['exact_terms']:
            add(coefficients[power], label,
                Fraction(numerator, denominator*baseline_scale*7260))

    pure = read('coupled_vector_320_t4_s4_source_manifest_v1.json', bindings)
    for k, branch, copy, numerator, denominator in pure['terms']:
        add(coefficients[3], ('old', k, branch, copy),
            Fraction(numerator, 1320*denominator))

    terms = {}
    counts = {}
    denominators = {}
    for power, module in coefficients.items():
        cleaned = {label: value for label, value in module.items() if value}
        terms[str(power)] = [[*label, value.numerator, value.denominator]
                             for label, value in sorted(cleaned.items())]
        counts[str(power)] = dict(sorted(Counter(label[0] for label in cleaned).items()))
        denominators[str(power)] = math.lcm(*(value.denominator for value in cleaned.values()))
    assert counts['0'] == {'old': 13}
    assert counts['3'] == {'old': 15}
    assert counts['1'].get('scalar') and counts['2'].get('scalar')
    report = {'schema': 'coupled-vector-320-t4-cubic-source-manifest-v1',
              'passed': True,
              'momentum_family': 'p=t(v1+s w1)',
              'unit': 'literal second-order source coefficient lists used by the certified cubic recurrences',
              'normalization': {
                  's0': 'fixed cubic D1 was multiplied by 105*55 and D0 by 105, hence source coefficient is the fixed cubic list divided by 55',
                  's1_s2': 'mixed cubic D1 was multiplied by 7260 and D0 by the selected solution scale; original terms divide by 7260, first old delta by selected_scale*7260, later deltas by baseline_scale*7260',
                  's3': 'pure cubic D1 was multiplied by 8*165 and final D0 source is 8*initial+delta, hence source manifest divides by 1320'},
              'terms': terms, 'nonzero_channels_by_coefficient': counts,
              'common_denominator_by_coefficient': denominators,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Coefficient normalization and channel inventory only. The fourth-order mixed defects, source constraints, physical quotient and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'counts': counts, 'denominators': denominators}), flush=True)


if __name__ == '__main__':
    main()
