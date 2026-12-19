#!/usr/bin/env python3
"""Joint guard after the accepted 81-term s3 grade-four correction."""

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

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OLD_FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
PRIOR_ZERO = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source, grade4, grade5, defect, fit, prior = [json.loads(path.read_text())
        for path in (SOURCE, GRADE4, GRADE5, DEFECT, OLD_FIT, PRIOR_ZERO)]
    assert all(x['passed'] for x in (source, grade4, grade5, defect, fit, prior))
    assert prior['exact_zero'] and len(fit['terms']) == 52
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    keys5 = {tuple(row[:3]) for row in grade5['residual_rows']}
    assert len(keys4) == len(keys5) == 96 and not keys4 & keys5
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    original = {tuple(row[:3]): tuple(row[3:]) for row in rows
                if tuple(row[:3]) in keys5}
    full_columns, bindings = images.read_columns(source)
    by_label = {label: (column, scale) for label, column, scale in
                zip(source['column_labels'], full_columns, source['source_scales'])}
    coefficients = {}
    for term in fit['terms']:
        label = term['label']
        assert label.startswith('old_k5_') and label in by_label
        assert term['integer_source_scale'] == by_label[label][1]
        coefficients[label] = Fraction(*term['integer_scaled_image_coefficient'])
    common = lcm(*(x.denominator for x in coefficients.values()))
    baseline = {}
    for key in keys5:
        pair = [common * x for x in original.get(key, (0, 0))]
        for label, coefficient in coefficients.items():
            value = common * coefficient
            column = by_label[label][0].get(key, (0, 0))
            pair[0] += int(value) * column[0]
            pair[1] += int(value) * column[1]
        if pair[0] or pair[1]:
            baseline[key] = tuple(pair)
    columns = [{key: value for key, value in column.items()
                if key in keys4 or key in keys5} for column in full_columns]
    ranks = {}
    for prime in (65521, 65537):
        result = rank.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [result['joint_image_rank'],
                             result['with_grade4_residual']]
    report = {
        'schema': 'coupled-vector-320-t4-s3-candidate-grade45-k56-screen-v1',
        'passed': True,
        'grade4_target_keys': len(keys4),
        'grade5_target_keys': len(keys5),
        'candidate_grade5_nonzero_target_keys': len(baseline),
        'physical_source_columns': 285,
        'explicit_source_columns': len(columns),
        'certified_zero_source_columns': 10,
        'baseline_integer_multiplier': common,
        'ranks_image_augmented': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SOURCE, GRADE4, GRADE5,
                                 DEFECT, OLD_FIT, PRIOR_ZERO, payload}},
        'boundary': ('Necessary 192-key guard for the accepted 81-term s3 '
                     'candidate, including its old k5 grade-five image. '
                     'The original-defect screen is not this baseline. '
                     'Other selected and full-target rows remain untested.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'grade5_nonzero': len(baseline)}), flush=True)


if __name__ == '__main__':
    main()
