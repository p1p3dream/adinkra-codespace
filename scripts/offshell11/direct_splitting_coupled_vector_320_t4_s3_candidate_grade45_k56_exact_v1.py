#!/usr/bin/env python3
"""Exact joint 192-key lift after the accepted 81-term s3 correction."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OLD_FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
PRIOR_ZERO = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
SCREEN = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_screen_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at(column, row):
    return column.get(tuple(row[:3]), (0, 0))[row[3]]


def main():
    assert not OUT.exists()
    source, grade4, grade5, defect, fit, prior, screen = [
        json.loads(path.read_text()) for path in
        (SOURCE, GRADE4, GRADE5, DEFECT, OLD_FIT, PRIOR_ZERO, SCREEN)]
    assert all(x['passed'] for x in
               (source, grade4, grade5, defect, fit, prior, screen))
    assert prior['exact_zero'] and screen['ranks_image_augmented'] == {
        '65521': [119, 119], '65537': [119, 119]}
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    keys5 = {tuple(row[:3]) for row in grade5['residual_rows']}
    keys = keys4 | keys5
    assert len(keys4) == len(keys5) == 96 and len(keys) == 192
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    original = {tuple(row[:3]): tuple(row[3:]) for row in rows
                if tuple(row[:3]) in keys5}
    full_columns, bindings = images.read_columns(source)
    by_label = {label: (column, scale) for label, column, scale in
                zip(source['column_labels'], full_columns, source['source_scales'])}
    old_coefficients = {}
    for term in fit['terms']:
        label = term['label']
        assert label.startswith('old_k5_') and label in by_label
        assert term['integer_source_scale'] == by_label[label][1]
        old_coefficients[label] = Fraction(
            *term['integer_scaled_image_coefficient'])
    common = lcm(*(x.denominator for x in old_coefficients.values()))
    assert common == screen['baseline_integer_multiplier']
    baseline = {}
    for key in keys5:
        pair = [common*x for x in original.get(key, (0, 0))]
        for label, coefficient in old_coefficients.items():
            column = by_label[label][0].get(key, (0, 0))
            pair[0] += int(common*coefficient)*column[0]
            pair[1] += int(common*coefficient)*column[1]
        if pair[0] or pair[1]:
            baseline[key] = tuple(pair)
    assert len(baseline) == screen['candidate_grade5_nonzero_target_keys']
    columns = [{key: value for key, value in column.items() if key in keys}
               for column in full_columns]
    modular = rank.dense_rank(columns, baseline, 65521)
    selected = modular['independent_indices']
    rows = modular['minor_rows']
    assert len(selected) == len(rows) == 119
    chosen = [columns[j] for j in selected]
    matrix = [[at(column, row) for column in chosen] for row in rows]
    scaled = exact.solve(matrix, [-at(baseline, row) for row in rows])
    nonzero = []
    for key in sorted(keys):
        for part in (0, 1):
            value = Fraction(baseline.get(key, (0, 0))[part])
            value += sum(coefficient*column.get(key, (0, 0))[part]
                         for coefficient, column in zip(scaled, chosen))
            if value:
                nonzero.append([*key, part, value.numerator, value.denominator])
    assert not nonzero, nonzero[:3]
    terms = [{'label': source['column_labels'][j],
              'source_scale': source['source_scales'][j],
              'incremental_image_coefficient': [(c/common).numerator,
                                                (c/common).denominator]}
             for j, c in zip(selected, scaled) if c]
    report = {
        'schema': 'coupled-vector-320-t4-s3-candidate-grade45-k56-exact-v1',
        'passed': True,
        'grade4_target_keys': len(keys4),
        'grade5_target_keys': len(keys5),
        'source_columns': len(columns),
        'baseline_integer_multiplier': common,
        'characteristic_zero_fit': True,
        'exact_zero_on_192_keys': True,
        'selected_basis_columns': selected,
        'terms': terms,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SOURCE, GRADE4, GRADE5,
                                 DEFECT, payload, OLD_FIT, PRIOR_ZERO, SCREEN,
                                 Path(images.__file__), Path(rank.__file__),
                                 Path(exact.__file__)}},
        'boundary': ('Exact incremental 192-key fit after the accepted 81-term '
                     's3 correction, preserving 96 grade-four guard keys and '
                     'repairing 96 grade-five keys. Other selected and full '
                     'target rows and higher grades remain untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'exact_zero': True}), flush=True)


if __name__ == '__main__':
    main()
