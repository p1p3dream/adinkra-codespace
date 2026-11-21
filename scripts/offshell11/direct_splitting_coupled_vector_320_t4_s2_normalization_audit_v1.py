#!/usr/bin/env python3
"""Audit the incremental-fit source scale against the selected grade-five gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
LOWER = BASE / 'coupled_vector_320_t4_s2_joint79_selected_grade5_full_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
ADDED = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade5_full_added_v1.json'
GATE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade5_full_gate_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_normalization_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(values):
    return {tuple(row[:3]): tuple(row[3:]) for row in values}


def main():
    assert not OUT.exists()
    lower = json.loads(LOWER.read_text())
    fit = json.loads(FIT.read_text())
    added = json.loads(ADDED.read_text())
    gate = json.loads(GATE.read_text())
    assert all(item['passed'] for item in (lower, fit, added, gate))
    assert fit['exact_zero'] and gate['exact_zero']
    lower_scale = lower['integer_source_multiplier']
    fit_scale = fit['common_integer_multiplier']
    assert lower_scale == 546982076549236190215802319
    assert fit_scale == added['integer_source_multiplier']
    assert lower['holdout_keys'] == added['target_keys'] == gate['target_keys'] == 357685
    low = rows(lower['residual_rows'])
    add = rows(added['added_rows'])
    keys = {tuple(row) for row in lower['selected_keys']}
    assert len(keys) == 357685 and set(low) <= keys and set(add) <= keys
    wrong_nonzero = 0
    first_wrong = None
    for key in sorted(keys):
        x = low.get(key, (0, 0))
        y = add.get(key, (0, 0))
        assert (fit_scale*x[0]+y[0], fit_scale*x[1]+y[1]) == (0, 0)
        # Fit/source conversion in the corrected runner divides by lower_scale.
        # The old runner omitted that division. Its residual is
        # (1-lower_scale)*x/lower_scale in physical source units.
        if x != (0, 0):
            wrong_nonzero += 1
            if first_wrong is None:
                first_wrong = {
                    'target_key': list(key),
                    'lower_integer_residual': list(x),
                    'fit_integer_image': list(y),
                    'unnormalized_residual': [
                        [Fraction((1-lower_scale)*value, lower_scale).numerator,
                         Fraction((1-lower_scale)*value, lower_scale).denominator]
                        for value in x],
                }
    assert wrong_nonzero and first_wrong
    report = {
        'schema': 'coupled-vector-320-t4-s2-normalization-audit-v1',
        'passed': True,
        'lower_integer_source_multiplier': lower_scale,
        'fit_integer_image_multiplier': fit_scale,
        'selected_grade_five_support_keys': len(keys),
        'normalized_combination_nonzero_keys': 0,
        'unnormalized_combination_nonzero_keys': wrong_nonzero,
        'first_unnormalized_witness': first_wrong,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), LOWER, FIT, ADDED, GATE)},
        'boundary': ('Exact coefficient-scale audit on the 357,685 originally '
                     'nonzero selected grade-five rows. It does not inspect '
                     'initially zero selected rows or unselected targets.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'unnormalized_nonzero': wrong_nonzero}), flush=True)


if __name__ == '__main__':
    main()
