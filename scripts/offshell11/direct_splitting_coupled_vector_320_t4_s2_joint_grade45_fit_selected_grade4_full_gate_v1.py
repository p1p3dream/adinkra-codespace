#!/usr/bin/env python3
"""Combine independent source replays on full selected grade-four support."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASELINE = BASE / 'coupled_vector_320_t4_s2_joint79_selected_grade4_full_v1.json'
ADDED = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade4_full_added_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
FIRST_BASELINE = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade4_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade4_full_gate_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): tuple(row[3:]) for row in rows}


def main():
    assert not OUT.exists()
    baseline = json.loads(BASELINE.read_text())
    added = json.loads(ADDED.read_text())
    fit = json.loads(FIT.read_text())
    first = json.loads(FIRST_BASELINE.read_text())
    assert all(item['passed'] for item in (baseline, added, fit, first))
    assert fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert baseline['integer_source_multiplier'] == first['integer_source_multiplier']
    assert added['fit'] == str(FIT.relative_to(ROOT))
    assert added['integer_source_multiplier'] == fit['common_integer_multiplier']
    keys = {tuple(key) for key in baseline['selected_keys']}
    assert len(keys) == baseline['holdout_keys'] == added['target_keys'] == 357058
    assert keys == {tuple(key) for key in added['selected_keys']}
    fixed = image(baseline['residual_rows'])
    correction = image(added['added_rows'])
    assert set(fixed) <= keys and set(correction) <= keys
    common = fit['common_integer_multiplier']
    residual = []
    for key in sorted(keys):
        x = fixed.get(key, (0, 0))
        y = correction.get(key, (0, 0))
        value = (common * x[0] + y[0], common * x[1] + y[1])
        if value != (0, 0):
            residual.append([*key, *value])
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-selected-grade4-full-gate-v1',
        'passed': True,
        'fit': str(FIT.relative_to(ROOT)),
        'target_keys': len(keys),
        'exact_zero': not residual,
        'nonzero_keys': len(residual),
        'first_nonzero': residual[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), BASELINE, ADDED, FIT, FIRST_BASELINE)},
        'boundary': ('Exact combination of independent fixed and added source '
                     'replays on all 357,058 originally nonzero selected '
                     'grade-four defect keys. Initially zero rows, unselected '
                     'targets, and global fourth-order closure remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'exact_zero': not residual,
                      'nonzero_keys': len(residual)}), flush=True)


if __name__ == '__main__':
    main()
