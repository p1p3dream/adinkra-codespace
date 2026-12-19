#!/usr/bin/env python3
"""Exact lower-band cokernel values for all five parity-eligible k3 heads."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
OLD_CONTRACTION = OLD / 'coupled_vector_320_full_scalar_contraction_k3_k2_v1.json'
HOOK_CONTRACTION = BASE / 'hook429_k3_targeted_k2_contraction_v1.json'
OLD_NORMAL = OLD / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
K3_SEAL = BASE / 'hook429_k3_full_active_wedge_injectivity_v1.json'
HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
REPAIR = BASE / 'hook429_k3_k2_first_s_lower_band_repair_v1.json'
OUT = BASE / 'hook429_k3_five_heads_k2_cokernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = (OLD_CONTRACTION, HOOK_CONTRACTION, OLD_NORMAL,
             K3_SEAL, HEADS, REPAIR)
    old, hook, normal, k3_seal, heads, repair = [
        json.loads(path.read_text()) for path in paths]
    assert all(data['passed'] for data in
               (old, hook, normal, k3_seal, heads, repair))
    old_scales = {row['source_column']: Fraction(
        row['primitive_to_unit_highest_numerator'],
        row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    hook_scales = [Fraction(*pair) for pair in
                   k3_seal['hook_primitive_to_unit_highest']]
    hook_channels = {row['hook_k3_local_column']: row['channels']
                     for row in hook['targeted_columns']}
    rows = []
    for index, head in enumerate(heads[
            'old_projection_rank_five_primitive_active_null_sections']):
        old_value = hook_value = ZERO
        for col, real, imaginary in head['old_coefficients']:
            channel = old['source_column_coordinates_by_radical_type'][
                col - 20][1]
            old_value += G(Fraction(real), Fraction(imaginary)) * G(
                Fraction(channel['numerator'][4], channel['denominator']) /
                old_scales[col])
        for local, real, imaginary in head['hook_k3_local_coefficients']:
            channel = hook_channels[local][1]
            hook_value += G(Fraction(real), Fraction(imaginary)) * G(
                Fraction(channel['numerator'][4], channel['denominator']) /
                hook_scales[local])
        total = old_value + hook_value
        k1_coefficient = -total / G(44)
        assert total + G(44) * k1_coefficient == ZERO
        rows.append({
            'head_index': index,
            'old_contraction': [old_value.r.numerator, old_value.r.denominator,
                                old_value.i.numerator, old_value.i.denominator],
            'hook_contraction': [hook_value.r.numerator, hook_value.r.denominator,
                                 hook_value.i.numerator, hook_value.i.denominator],
            'total_cokernel': [total.r.numerator, total.r.denominator,
                               total.i.numerator, total.i.denominator],
            'old_k1_column3_first_s_coefficient': [
                k1_coefficient.r.numerator, k1_coefficient.r.denominator,
                k1_coefficient.i.numerator, k1_coefficient.i.denominator],
        })
    assert rows[1]['total_cokernel'] == [11088, 1, 0, 1]
    assert rows[1]['old_k1_column3_first_s_coefficient'] == [-252, 1, 0, 1]
    assert repair['degree2_active_plus_old_k1_wedge_rank'] == 16
    report = {
        'schema': 'hook429_k3_five_heads_k2_cokernel_v1',
        'passed': True,
        'heads': rows,
        'all_five_degree2_first_s_bands_have_a_solution': True,
        'proof': 'Every displayed parity-eligible k3 active-null head uses only the nine targeted hook columns whose full-tensor k3-to-k2 contractions are certified. Unit-highest normalization gives its exact degree-two active cokernel value. The old k1 column 3 wedges with coefficient 44 into that row, so the displayed first-s coefficient removes the cokernel. The previously certified 16-by-29 active block then spans all remaining target coordinates together with this k1 wedge.',
        'boundary': 'This closes only solvability of the first-s degree-two target band for the five displayed heads. Corrections can generate other bands. It is not a complete regular identity, scalar image, source admissibility test, or irreducibility result.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'values': [row['total_cokernel'] for row in rows]}))


if __name__ == '__main__':
    main()
