#!/usr/bin/env python3
"""Independent rowwise audit of the corrected 192-key incremental fit."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OLD_FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
PRIOR_ZERO = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
SCREEN = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_screen_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_exact_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_candidate_grade45_k56_independent_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    files = (SOURCE, GRADE4, GRADE5, DEFECT, OLD_FIT, PRIOR_ZERO, SCREEN, FIT)
    source, grade4, grade5, defect, old_fit, prior, screen, fit = [
        json.loads(path.read_text()) for path in files]
    assert all(x['passed'] for x in
               (source, grade4, grade5, defect, old_fit, prior, screen, fit))
    assert prior['exact_zero'] and fit['exact_zero_on_192_keys']
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    keys5 = {tuple(row[:3]) for row in grade5['residual_rows']}
    assert len(keys4) == len(keys5) == 96
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    original = {tuple(row[:3]): tuple(row[3:]) for row in rows
                if tuple(row[:3]) in keys5}
    columns, bindings = images.read_columns(source)
    by_label = {label: (column, scale) for label, column, scale in
                zip(source['column_labels'], columns, source['source_scales'])}
    old = {term['label']: Fraction(*term['integer_scaled_image_coefficient'])
           for term in old_fit['terms']}
    new = {term['label']: Fraction(*term['incremental_image_coefficient'])
           for term in fit['terms']}
    assert len(old) == 52 and len(new) == 119
    assert all(term['source_scale'] == by_label[term['label']][1]
               for term in fit['terms'])
    coefficients = old.copy()
    for label, value in new.items():
        coefficients[label] = coefficients.get(label, 0) + value
    residual = []
    for key in sorted(keys4 | keys5):
        for part in (0, 1):
            value = Fraction(original.get(key, (0, 0))[part])
            # At grade four the previously accepted 81-term candidate is
            # already exactly zero, so only the incremental terms act.
            terms = new if key in keys4 else coefficients
            value = Fraction(0) if key in keys4 else value
            value += sum(c * by_label[label][0].get(key, (0, 0))[part]
                         for label, c in terms.items())
            if value:
                residual.append([*key, part, value.numerator, value.denominator])
    assert not residual, residual[:3]
    label = fit['terms'][0]['label']
    mutation_detected = any(by_label[label][0].get(key, (0, 0))[part]
                            for key in keys4 | keys5 for part in (0, 1))
    assert mutation_detected
    report = {
        'schema': 'coupled-vector-320-t4-s3-candidate-grade45-k56-independent-audit-v1',
        'passed': True,
        'grade4_keys_checked': len(keys4),
        'grade5_keys_checked': len(keys5),
        'old_candidate_k5_terms': len(old),
        'incremental_terms': len(new),
        'exact_zero': True,
        'first_coefficient_mutation_detected': mutation_detected,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), payload, Path(images.__file__),
                                 *files}},
        'boundary': ('Independent rowwise exact replay of saved images and '
                     'candidate baseline on 192 keys. It does not independently '
                     'rebuild source transport or test other target rows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': True}), flush=True)


if __name__ == '__main__':
    main()
