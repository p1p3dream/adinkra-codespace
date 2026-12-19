#!/usr/bin/env python3
"""Isolate the unique old four-form degree-two head in the regular kernel."""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from certify_hook429_low_degree_mixed_null_relation_v1 import G, ZERO, kernel, primitive


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
LIFTS = BASE / 'hook429_degree02_polynomial_lifts_v1.json'
OLD_INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OLD_K1 = OLD / 'coupled_vector_320_source_scalar_n1_v1.json'
OLD_K2 = OLD / 'coupled_vector_320_full_scalar_source_k2_v1.json'
OUT = BASE / 'hook429_degree02_form_leading_section_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dot(row, vector):
    return sum((a * b for a, b in zip(row, vector)), ZERO)


def combine(vectors, coefficients):
    return [sum((coefficients[k] * vector[j]
                 for k, vector in enumerate(vectors)), ZERO)
            for j in range(len(vectors[0]))]


def main():
    lifts = json.loads(LIFTS.read_text())
    index = json.loads(OLD_INDEX.read_text())
    k1 = json.loads(OLD_K1.read_text())
    k2 = json.loads(OLD_K2.read_text())
    assert all(data['passed'] for data in (lifts, index, k1, k2))
    assert len(lifts['solutions']) == 5
    assert all(record[0] == 'form' for line in k1['basis'][:4]
               for record in line)
    fourform = [0, 1, 2, 3, 4, 5]
    degree2_form = [7, 8, 9, 10, 12, 13, 14, 15, 16, 17]
    assert all(all(record[0] == 'form'
                   for record in k2['blocks'][j - 7]['primitive_coefficients'])
               for j in degree2_form)
    v0 = [[G(Fraction(r), Fraction(i)) for r, i in
           item['constant_source_gaussian_integers']]
          for item in lifts['solutions']]
    v1 = [[G(Fraction(r), Fraction(i)) for r, i in
           item['s_source_gaussian_integers']]
          for item in lifts['solutions']]
    p0 = [[vector[j] for vector in v0] for j in fourform]
    p1 = [[vector[j] for vector in v1] for j in fourform]
    rank0, _, null_basis = kernel(p0)
    assert rank0 == 4 and len(null_basis) == 1
    c0 = null_basis[0]
    defect = [dot(row, c0) for row in p1]
    augmented_rank, _, augmented_basis = kernel([
        row + [defect[i]] for i, row in enumerate(p0)])
    assert augmented_rank == rank0
    selected = next(vector for vector in augmented_basis if vector[-1])
    c1 = [z / selected[-1] for z in selected[:-1]]
    assert all(dot(row, c1) + defect[j] == ZERO
               for j, row in enumerate(p0))
    assert dot(p1[0], c0)
    t = -dot(p1[0], c1) / dot(p1[0], c0)
    c1 = [a + t * b for a, b in zip(c1, c0)]
    assert all(not dot(row, c1) for row in p1)
    source0 = combine(v0, c0)
    source1 = [a + b for a, b in zip(combine(v1, c0), combine(v0, c1))]
    source2 = combine(v1, c1)
    assert all(not source[j] for source in (source0, source1, source2)
               for j in fourform)
    assert any(source0[j] for j in degree2_form)
    primitive_vector, raw = primitive(source0 + source1 + source2)
    assert len(raw) == 3 * 47
    assert all(not primitive_vector[power * 47 + j]
               for power in range(3) for j in fourform)
    assert all(raw[j][1] == 0 for j in degree2_form)
    old_form_content = math.gcd(*(raw[j][0] for j in degree2_form))
    assert old_form_content > 0
    reduced_old_form = {j: raw[j][0] // old_form_content
                        for j in degree2_form if raw[j][0]}
    assert reduced_old_form == {7: 22, 13: -42, 14: -7, 16: -11}
    report = {
        'schema': 'hook429_degree02_form_leading_section_v1', 'passed': True,
        'near_null_parameter': 'p=v1+s*w1',
        'old_fourform_low_degree_projection_rank_at_s0': rank0,
        'old_fourform_degree0_and1_columns': fourform,
        'old_fourform_degree2_columns': degree2_form,
        'unique_low_form_quotient_dimension': 1,
        'polynomial_source_degree_bound': 2,
        'source_gaussian_integers_by_s_power': [
            [list(pair) for pair in raw[power * 47:(power + 1) * 47]]
            for power in range(3)],
        'source_supports_by_s_power': [
            [j for j in range(47) if primitive_vector[power * 47 + j]]
            for power in range(3)],
        'old_fourform_degree0_and1_zero_for_all_s': True,
        'old_fourform_degree2_nonzero_at_s0': True,
        'old_fourform_degree2_primitive_combination': [
            [j, value] for j, value in sorted(reduced_old_form.items())],
        'old_fourform_degree2_content_in_displayed_source': old_form_content,
        'proof': 'The degree-zero/one old four-form projection of the certified five-section kernel has rank four at s=0, hence a unique null direction. Its first and second polynomial coefficients are canceled by an explicit degree-one combination of the five source sections. Since every section is an exact mixed constraint identity, their polynomial combination is exact. Its old four-form part is supported only in radical degree two.',
        'boundary': 'A unique old-four-form degree-two-leading section in the restricted fixed physical-factor regular kernel, not a nonzero intrinsic Fhat image. Vector old-source terms and hook terms remain. Source membership, charge/gauge descent and off-shell irreducibility remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (LIFTS, OLD_INDEX, OLD_K1, OLD_K2, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support_sizes': [len(x) for x in
                                        report['source_supports_by_s_power']]}))


if __name__ == '__main__':
    main()
