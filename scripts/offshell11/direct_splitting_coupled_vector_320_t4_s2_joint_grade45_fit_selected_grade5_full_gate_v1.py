#!/usr/bin/env python3
"""Combine independent replays on full selected grade-five defect support."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FIRST = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
SECOND = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v2.json'
BASELINE = BASE / 'coupled_vector_320_t4_s2_joint79_selected_grade5_full_v1.json'
ADDED = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade5_full_added_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_selected_grade5_full_gate_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): tuple(row[3:]) for row in rows}


def main():
    assert not OUT.exists()
    first = json.loads(FIRST.read_text())
    second = json.loads(SECOND.read_text())
    baseline = json.loads(BASELINE.read_text())
    added = json.loads(ADDED.read_text())
    fit = json.loads(FIT.read_text())
    assert all(item['passed'] for item in (first, second, baseline, added, fit))
    assert fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert added['fit'] == str(FIT.relative_to(ROOT))
    assert first['integer_source_multiplier'] == second['integer_source_multiplier'] == baseline['integer_source_multiplier']
    keys = {tuple(key) for key in baseline['selected_keys']}
    assert len(keys) == baseline['holdout_keys'] == added['target_keys'] == 357685
    assert keys == {tuple(key) for key in added['selected_keys']}
    assert set(image(first['residual_rows'])) | set(image(second['residual_rows'])) <= keys
    baseline_image = image(baseline['residual_rows'])
    correction = image(added['added_rows'])
    assert set(baseline_image) <= keys and set(correction) <= keys
    common = fit['common_integer_multiplier']
    assert common == added['integer_source_multiplier']
    residual = []
    for key in sorted(keys):
        x = baseline_image.get(key, (0, 0))
        y = correction.get(key, (0, 0))
        value = (common*x[0] + y[0], common*x[1] + y[1])
        if value != (0, 0):
            residual.append([*key, *value])
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-selected-grade5-full-gate-v1',
        'passed': True,
        'fit': str(FIT.relative_to(ROOT)),
        'target_keys': 357685,
        'nonzero_keys': len(residual),
        'exact_zero': not residual,
        'first_nonzero': residual[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), FIRST, SECOND, BASELINE, ADDED, FIT)},
        'boundary': ('Exact 357,685-key nonzero selected grade-five support test of the fixed '
                     'lower-order candidate plus its 104-term correction. '
                     'A pass is not global closure; a failure excludes only '
                     'this fitted source, not other guard-nullspace choices.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': report['exact_zero'],
                      'nonzero_keys': len(residual)}), flush=True)


if __name__ == '__main__':
    main()
