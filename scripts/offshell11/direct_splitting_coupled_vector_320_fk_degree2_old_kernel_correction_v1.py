#!/usr/bin/env python3
"""Audit the archived three purported degree-two scalar kernel leaders."""

import collections
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE / 'coupled_vector_320_fk_n0_degree2_scalar_kernel_basis_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k2_v1.json'
FACTOR = BASE / 'coupled_vector_320_even_factor_36_84_highest_v1.json'
ACTIVE = BASE / 'coupled_vector_320_fk_degree2_factor_block_v1.json'
PHYSICAL = BASE / 'coupled_vector_320_even_factor_36_84_physical_v1.json'
RANKS = BASE / 'coupled_vector_320_fk_lowdegree_rank_audit_v2.json'
SECTION = BASE / 'coupled_vector_320_fk_finite_null_scalar_section_v1.json'
OUT = BASE / 'coupled_vector_320_fk_degree2_old_kernel_correction_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def factor_key(record):
    kind, axes, physical_kind, physical_axes = record[:4]
    return kind, tuple(axes), physical_kind, tuple(physical_axes)


def main():
    old = json.loads(OLD.read_text())
    radical = json.loads(RADICAL.read_text())['irreps']
    factor = json.loads(FACTOR.read_text())['source']
    active = json.loads(ACTIVE.read_text())['blocks']
    physical = json.loads(PHYSICAL.read_text())
    ranks = json.loads(RANKS.read_text())['blocks']
    section = json.loads(SECTION.read_text())
    assert all(x['passed'] for x in (old, json.loads(RADICAL.read_text()),
                                     json.loads(FACTOR.read_text()),
                                     json.loads(ACTIVE.read_text()), physical,
                                     json.loads(RANKS.read_text()), section))
    assert [x['highest_weight'] for x in radical] == [x['weight_doubled']
                                                       for x in factor]
    checks = []
    for index, scalar in enumerate(old['blocks']):
        irrep = 0 if index == 0 else 1
        highest = radical[irrep]
        covector = {tuple(sorted(15 - a for a in axes)): -value
                    for axes, value in highest['basis_support']}
        projected = collections.defaultdict(int)
        for *factor_record, radical_axes, value in scalar['primitive_coefficients']:
            projected[factor_key(factor_record)] += (
                covector.get(tuple(radical_axes), 0) * value)
        projected = {key: value for key, value in projected.items() if value}
        source_coefficients = scalar['highest_source_coefficients']
        seed = collections.defaultdict(int)
        for coefficient, line in zip(source_coefficients, factor[irrep]['basis']):
            for record in line:
                seed[factor_key(record)] += coefficient * record[-1]
        seed = {key: value for key, value in seed.items() if value}
        assert set(projected) == set(seed)
        ratios = {Fraction(projected[key], value)
                  for key, value in seed.items()}
        assert len(ratios) == 1
        scalar_ratio = next(iter(ratios))
        assert scalar_ratio and all(projected[key] == scalar_ratio * value
                                    for key, value in seed.items())
        assert active[irrep]['weight_doubled'] == scalar['weight_doubled']
        assert physical['source'][irrep]['weight_doubled'] == scalar['weight_doubled']
        matrix = active[irrep]['coefficient_numerators']
        denominator = active[irrep]['coefficient_denominator']
        output = []
        for row in matrix:
            real = sum(Fraction(z[0], denominator) * scalar_ratio * coefficient
                       for z, coefficient in zip(row, source_coefficients))
            imag = sum(Fraction(z[1], denominator) * scalar_ratio * coefficient
                       for z, coefficient in zip(row, source_coefficients))
            output.append([real, imag])
        assert any(real or imag for real, imag in output)
        checks.append({
            'old_label': ['36', '84a', '84b'][index],
            'radical_weight_doubled': scalar['weight_doubled'],
            'archived_highest_source_coefficients': source_coefficients,
            'signed_highest_projection_scale': [scalar_ratio.numerator,
                                                scalar_ratio.denominator],
            'active_highest_output': [[re.numerator, re.denominator,
                                       im.numerator, im.denominator]
                                      for re, im in output],
            'active_output_nonzero_rows': [i for i, (re, im) in enumerate(output)
                                           if re or im],
            'actual_factor_kernel_basis': ranks[1 + irrep]['primitive_kernel_basis'],
        })
    a, b = checks[1:]
    combination = []
    for row_a, row_b in zip(a['active_highest_output'],
                            b['active_highest_output']):
        real = 4 * Fraction(row_a[0], row_a[1]) - 21 * Fraction(row_b[0], row_b[1])
        imag = 4 * Fraction(row_a[2], row_a[3]) - 21 * Fraction(row_b[2], row_b[3])
        combination.append([real.numerator, real.denominator,
                            imag.numerator, imag.denominator])
    assert any(re or im for re, _, im, _ in combination)
    report = {
        'schema': 'coupled-vector-320-fk-degree2-old-kernel-correction-v1',
        'passed': True,
        'old_degree2_kernel_claim_valid': False,
        'archived_finite_section_diagonal_gate_valid': False,
        'checks': checks,
        'four_a_minus_twentyone_b_active_output': combination,
        'four_a_minus_twentyone_b_nonzero_rows': [i for i, (re, _, im, _)
                                                  in enumerate(combination)
                                                  if re or im],
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (OLD, RADICAL, FACTOR, ACTIVE, PHYSICAL,
                          RANKS, SECTION, Path(__file__))},
        'boundary': 'Correction of the archived degree-two scalar kernel claim. All three purported leaders have nonzero diagonal active images in the certified physical factor map; their stated finite null section fails already at radical degree two. This does not rule out correctly normalized kernel leaders or other coupled-parent constructions.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'leader_nonzero_rows': [x['active_output_nonzero_rows']
                                               for x in checks],
                      'section_nonzero_rows': report[
                          'four_a_minus_twentyone_b_nonzero_rows']}))


if __name__ == '__main__':
    main()
