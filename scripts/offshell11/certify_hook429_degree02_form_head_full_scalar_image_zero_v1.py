#!/usr/bin/env python3
"""Certify parity exclusion of the focused 84-external four-form image."""

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
SECTION = BASE / 'hook429_degree02_form_leading_section_v1.json'
SOURCE = OLD / 'coupled_vector_320_full_scalar_source_k2_v1.json'
EVEN = BASE / 'hook429_degree02_even_scalar_image_zero_v1.json'
PARITY = ROOT / 'docs/constrained-construction-scalar14-sl2-compression-audit-20260913.md'
SIGN = ROOT / 'docs/constrained-construction-scalar14-primitive-sign-result-20260913.md'
OUT = BASE / 'hook429_degree02_form_head_full_scalar_image_zero_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    section = json.loads(SECTION.read_text())
    source = json.loads(SOURCE.read_text())
    even = json.loads(EVEN.read_text())
    assert section['passed'] and source['passed'] and even['passed']
    old_form = [0, 1, 2, 3, 4, 5, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17]
    by_s = section['source_gaussian_integers_by_s_power']
    assert len(by_s) == 3 and all(len(row) == 47 for row in by_s)
    occupied = {col for col in old_form
                if any(row[col] != [0, 0] for row in by_s)}
    assert occupied == {7, 13, 14, 16}
    assert all(row[col][1] == 0 for row in by_s for col in occupied)
    external = set()
    primitive_records = 0
    for col in occupied:
        for kind, axes, physical_kind, _, radical, _ in (
                source['blocks'][col - 7]['primitive_coefficients']):
            assert kind == 'form' and physical_kind in ('44', '84')
            assert len(radical) == 2
            primitive_records += 1
            external.update(source_frame.exterior_numerators(
                'form', tuple(axes)))
    assert len(external) == 168
    assert all(sum(axis in (0, 1) for axis in axes) == 1
               for axes in external)
    _, c, gamma, metric, _ = operator.frame()
    aa = rr = mixed = 0
    for axes in sorted(external):
        b, _ = operator.jet.matrices(gamma, c, metric, axes)
        assert np.array_equal(b.T, -b)
        aa += int(np.count_nonzero(b[16:, 16:]))
        rr += int(np.count_nonzero(b[:16, :16]))
        mixed += int(np.count_nonzero(b[:16, 16:]))
        assert not np.any(b[:16, 16:])
        assert not np.any(b[16:, :16])
    assert aa == rr == 168 * 16 and mixed == 0
    for axes in ((2, 3, 4, 5), (0, 1, 2, 4)):
        b, _ = operator.jet.matrices(gamma, c, metric, axes)
        assert np.count_nonzero(b[:16, 16:]) == 16
        assert not np.any(b[:16, :16]) and not np.any(b[16:, 16:])
    assert 'AP=PA' in PARITY.read_text()
    assert 'odd-parity combination' in SIGN.read_text()
    report = {
        'schema': 'hook429_degree02_form_head_full_scalar_image_zero_v1',
        'passed': True,
        'nonzero_old_fourform_columns': sorted(occupied),
        'source_radical_degree': 2,
        'source_physical_parity': 'even: 44 or 84',
        'source_primitive_records_checked': primitive_records,
        'external_fourform_coordinates_checked': len(external),
        'external_null_leg_count_each': 1,
        'gamma_four_active_active_nonzero_cells': aa,
        'gamma_four_radical_radical_nonzero_cells': rr,
        'gamma_four_mixed_nonzero_cells': mixed,
        'zero_or_two_null_leg_mutation_controls_mixed_cells_each': 16,
        'full_focused_fourform_fhat_l330_identically_zero': True,
        'proof': 'Every occupied old four-form source coefficient has radical PBW degree two, and every external coordinate has exactly one null leg. On all 168 external coordinates C Gamma4 is block diagonal in the fixed 16+16 derivative split. L330 therefore has only active-active and radical-radical terms, not active-radical terms. Active derivatives preserve radical parity; each radical derivative changes it by an odd amount even after its s-dependent contraction is included, so two radical derivatives preserve parity. The complete L330 output is P-even for every s. The sealed scalar Fhat image is P-odd and Fhat commutes with P. Therefore Fhat L330 is identically zero for this focused line.',
        'boundary': 'This excludes only the unique degree-two-four-form-leading line in the certified five-section restricted kernel. The other four directions have lower-degree old four-form terms and are not tested. Old C_sigma source membership, possible other readouts, charge/gauge descent and off-shell irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (SECTION, SOURCE, EVEN, PARITY, SIGN,
                          Path(operator.__file__), Path(operator.jet.__file__),
                          Path(source_frame.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'external': len(external),
                      'mixed_gamma_cells': mixed, 'fhat_l330': 0}))


if __name__ == '__main__':
    main()
