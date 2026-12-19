#!/usr/bin/env python3
"""Parity no-image theorem for the five-section low-degree mixed kernel."""

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
LIFTS = BASE / 'hook429_degree02_polynomial_lifts_v1.json'
RANK = BASE / 'hook429_degree02_mixed_regular_screen_v1.json'
K0 = OLD / 'coupled_vector_320_morita_source_scalar_n0_v1.json'
K1 = OLD / 'coupled_vector_320_source_scalar_n1_v1.json'
K2 = OLD / 'coupled_vector_320_full_scalar_source_k2_v1.json'
FOCUSED = BASE / 'hook429_degree02_form_head_full_scalar_image_zero_v1.json'
IMAGE = ROOT / 'results/constrained_construction_scalar14_image_generator_v1/normal.json'
SIGN = ROOT / 'docs/constrained-construction-scalar14-primitive-sign-result-20260913.md'
PARITY = ROOT / 'docs/constrained-construction-scalar14-sl2-compression-audit-20260913.md'
OUT = BASE / 'hook429_degree02_kernel_scalar_image_zero_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    lifts = json.loads(LIFTS.read_text())
    rank = json.loads(RANK.read_text())
    k0 = json.loads(K0.read_text())
    k1 = json.loads(K1.read_text())
    k2 = json.loads(K2.read_text())
    focused = json.loads(FOCUSED.read_text())
    image = json.loads(IMAGE.read_text())
    assert all(row['passed'] for row in
               (lifts, rank, k0, k1, k2, focused, image))
    assert len(lifts['solutions']) == 5
    assert rank['constant_coefficient_rank'] == 42
    assert rank['constant_coefficient_kernel_dimension'] == 5
    assert rank['matrix_shape'] == [50, 47]
    sources = {}
    for col in (0, 1):
        sources[col] = (0, [row[1] for row in k0['basis'][col]])
    for col in (2, 3, 4, 5):
        sources[col] = (1, [row[1] for row in k1['basis'][col - 2]])
    for col in (7, 8, 9, 10, 12, 13, 14, 15, 16, 17):
        sources[col] = (2, [row[1] for row in
                             k2['blocks'][col - 7]['primitive_coefficients']])
    old_form_columns = set(sources)
    used = set()
    for solution in lifts['solutions']:
        for key in ('constant_source_gaussian_integers',
                    's_source_gaussian_integers'):
            used.update(col for col in old_form_columns
                        if solution[key][col] != [0, 0])
    assert used == {0, 1, 2, 5, 7, 13, 14, 16}
    _, c, gamma, metric, _ = operator.frame()
    external_cache = {}
    columns = []
    for col in sorted(used):
        radical_degree, abstract_axes = sources[col]
        external = set()
        for axes in abstract_axes:
            external.update(source_frame.exterior_numerators(
                'form', tuple(axes)))
        null_counts = {sum(axis in (0, 1) for axis in axes)
                       for axes in external}
        assert len(null_counts) == 1
        null_count = next(iter(null_counts))
        expected = {0: 1, 1: 1, 2: 0, 5: 2,
                    7: 1, 13: 1, 14: 1, 16: 1}[col]
        assert null_count == expected
        for axes in external:
            if axes not in external_cache:
                b, _ = operator.jet.matrices(gamma, c, metric, axes)
                assert np.array_equal(b.T, -b)
                aa = int(np.count_nonzero(b[16:, 16:]))
                rr = int(np.count_nonzero(b[:16, :16]))
                mixed = int(np.count_nonzero(b[:16, 16:]))
                external_cache[axes] = aa, rr, mixed
            aa, rr, mixed = external_cache[axes]
            if null_count == 1:
                assert (aa, rr, mixed) == (16, 16, 0)
            else:
                assert (aa, rr, mixed) == (0, 0, 16)
        derivative_radical_parity = 0 if null_count == 1 else 1
        output_parity = (radical_degree + derivative_radical_parity) % 2
        assert output_parity == 0
        columns.append({
            'old_column': col,
            'source_radical_degree': radical_degree,
            'external_null_legs': null_count,
            'external_coordinates': len(external),
            'gamma_four_block': 'diagonal' if null_count == 1 else 'mixed',
            'output_radical_parity': 'even',
        })
    assert len(external_cache) == 330
    assert sum(bool(aa or rr) for aa, rr, _ in external_cache.values()) == 168
    assert sum(bool(mixed) for _, _, mixed in external_cache.values()) == 162
    assert [row['degree'] for row in image['degree_projections']] == [
        3, 5, 7, 9, 11, 13]
    assert 'odd-parity combination' in SIGN.read_text()
    assert 'AP=PA' in PARITY.read_text()
    report = {
        'schema': 'hook429_degree02_kernel_scalar_image_zero_v1',
        'passed': True,
        'regular_kernel_rank': 5,
        'old_fourform_columns_used': sorted(used),
        'old_fourform_columns': columns,
        'complete_gamma_four_external_coordinates_checked': len(external_cache),
        'diagonal_gamma_four_coordinates': 168,
        'mixed_gamma_four_coordinates': 162,
        'all_old_fourform_l330_outputs_even_radical_parity': True,
        'all_five_regular_sections_fhat_l330_identically_zero': True,
        'proof': 'Every old four-form coefficient in the five certified polynomial sections belongs to one of the eight listed columns. Direct physical-frame expansion and all 330 exact C Gamma4 matrices show: one external null leg gives two same-half derivative slots, while zero or two null legs give one derivative in each half. The source radical degrees are respectively even for the one-null columns and odd for the zero/two-null columns. At every s, a radical derivative changes PBW degree by an odd amount, whereas an active derivative preserves it. Thus every L330 output has even radical parity. The exact scalar Fhat image is odd and Fhat commutes with radical parity. Therefore Fhat L330 vanishes identically on the five polynomial sections and their O-span. Their reductions form a basis of the null-fibre kernel, so they generate the restricted regular kernel over the near-null local ring.',
        'boundary': 'No scalar image through the specified Fhat L330 readout in the fixed physical-factor old-vector/four-form plus hook429 scalar source degrees at most two. This is not a theorem about higher source degrees, another curvature readout, derivative-mixing parents outside this module, C_sigma source membership, or irreducibility.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (LIFTS, RANK, K0, K1, K2, FOCUSED, IMAGE,
                          SIGN, PARITY, Path(operator.__file__),
                          Path(operator.jet.__file__),
                          Path(source_frame.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'kernel_rank': 5,
                      'external_checked': len(external_cache),
                      'fhat_l330_rank': 0}))


if __name__ == '__main__':
    main()
