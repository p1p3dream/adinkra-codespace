#!/usr/bin/env python3
"""Apply the complete first-order low-band dual to all five k3 heads."""

import hashlib
import json
from fractions import Fraction
from math import gcd
from functools import reduce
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
LOW_BAND = BASE / 'hook429_k3_first_s_full_low_band_obstruction_v1.json'
OUT = BASE / 'hook429_k3_all_heads_first_s_low_band_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def channel_values(channel):
    return [G(Fraction(value, channel['denominator']))
            for value in channel['numerator']]


def main():
    inputs = (OLD_CONTRACTION, HOOK_CONTRACTION, OLD_NORMAL,
              K3_SEAL, HEADS, LOW_BAND)
    old, hook, normal, seal, heads, low = [
        json.loads(path.read_text()) for path in inputs]
    assert all(item['passed'] for item in (old, hook, normal,
                                           seal, heads, low))
    assert low['complete_first_s_low_band_matrix_shape'] == [26, 47]
    assert low['exact_rank'] == 24
    assert low['left_cokernel_duals'][1] == [
        [2, 0, 7], [3, 0, 33], [7, 0, -42], [22, 16128, 0]]
    old_scales = {
        row['source_column']: Fraction(
            row['primitive_to_unit_highest_numerator'],
            row['primitive_to_unit_highest_denominator'])
        for row in normal['primitive_source_scales_k0_k4']}
    hook_scales = [Fraction(*pair)
                   for pair in seal['hook_primitive_to_unit_highest']]
    hook_columns = {row['hook_k3_local_column']: row['channels']
                    for row in hook['targeted_columns']}
    sections = heads['old_projection_rank_five_primitive_active_null_sections']
    assert len(sections) == 5
    coordinates = []
    for head in sections:
        vector = [ZERO] * 16
        for col, real, imag in head['old_coefficients']:
            channels = old['source_column_coordinates_by_radical_type'][col - 20]
            values = [value for channel in channels
                      for value in channel_values(channel)]
            assert len(values) == 16
            factor = G(Fraction(real), Fraction(imag)) / G(old_scales[col])
            vector = [a + factor * b for a, b in zip(vector, values)]
        for col, real, imag in head['hook_k3_local_coefficients']:
            values = [value for channel in hook_columns[col]
                      for value in channel_values(channel)]
            assert len(values) == 16
            factor = G(Fraction(real), Fraction(imag)) / G(hook_scales[col])
            vector = [a + factor * b for a, b in zip(vector, values)]
        coordinates.append(vector)
    assert all(not vector[12].i and vector[12].r.denominator == 1
               for vector in coordinates)
    row12 = [int(vector[12].r) for vector in coordinates]
    assert row12 == [0, 11088, -25344, 50688, 0]
    pairings = [16128 * value for value in row12]
    divisor = reduce(gcd, row12)
    primitive = [value // divisor for value in row12]
    assert primitive == [0, 7, -16, 32, 0]
    assert pairings[1] == low['second_dual_pairing_with_leading_head_first_s_rhs']
    report = {
        'schema': 'hook429_k3_all_heads_first_s_low_band_v1',
        'passed': True,
        'category': low['category'].replace('displayed degree-three head',
                                            'five parity-eligible degree-three active-null heads'),
        'head_count': 5,
        'degree3_contraction_target2_local_row12': row12,
        'complete_first_s_low_band_dual_pairings': pairings,
        'primitive_obstruction_row_on_head_coefficients': primitive,
        'regular_first_s_low_band_necessary_equation': '7*a1-16*a2+32*a3=0',
        'low_band_surviving_head_subspace_dimension': 4,
        'individual_heads_excluded_by_this_dual': [1, 2, 3],
        'individual_heads_not_excluded_by_this_dual': [0, 4],
        'proof': 'All five primitive parity-eligible active-null heads start at radical degree three, so their first-s inhomogeneous target degrees zero and one vanish. Their exact old-plus-hook contractions into target degree two have local row-12 coordinates 0, 11088, -25344, 50688, 0. The independently certified complete low-band correction map has an exact left dual whose target-degree-two coefficient is 16128 and whose remaining support lies in target degree one. Therefore its obstruction on a general linear combination is 16128*1584*(7*a1-16*a2+32*a3). This is one nonzero linear constraint, leaving a four-dimensional necessary low-band head space. It excludes heads 1, 2 and 3 individually, not every combination of them.',
        'boundary': 'This is a necessary first-order low-band test only. Passing it does not establish a complete regular lift, physical scalar image, gauge descent, or irreducibility. No statement is made about higher-leading heads or changed source categories.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (*inputs, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'primitive_obstruction_row': primitive,
                      'surviving_dimension': 4}))


if __name__ == '__main__':
    main()
