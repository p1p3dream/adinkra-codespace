#!/usr/bin/env python3
"""Independent two-row final necessary selector audit for strict grade16."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade16-h7-complete-ambient-two-row-candidate.json"
N6 = P06 / "actual-image-curvature-fourform-grade16-h7-n6-full-independent-audit.json"
N6_WEDGE = P06 / "actual-image-selector-n6-radial-wedge-independent-audit.json"
N6_WEIGHTS = P06 / "actual-image-curvature-fourform-grade16-h7-n6-weight-independent-audit.json"
H7_TARGET = P06 / "actual-image-curvature-fourform-grade16-h7-q1extra-independent-audit.json"
H5 = P06 / "actual-image-curvature-fourform-grade16-h5-complete-independent-audit.json"
H3 = P06 / "actual-image-curvature-fourform-grade16-h3-three-row-independent-audit.json"
H1 = P06 / "actual-image-curvature-fourform-grade16-q4-h1-independent-audit.json"
FULL = P06 / "actual-image-curvature-fourform-grade16-full13-independent-audit.json"
OUT = P06 / "actual-image-curvature-fourform-grade16-h7-complete-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant2(a):
    return a[0][0]*a[1][1] - a[0][1]*a[1][0]


def main():
    paths = (PRIMARY, N6, N6_WEDGE, N6_WEIGHTS, H7_TARGET, H5, H3, H1, FULL)
    records = {path: json.loads(path.read_text()) for path in paths}
    assert all(record["passed"] for record in records.values())
    primary = records[PRIMARY]
    n6 = records[N6]
    target = records[H7_TARGET]
    assert primary["promotion_pending_independent_N6_replay"]
    assert n6["complete_raw_weight_columns_zero_per_row"] == 335372
    assert n6["selected_full_PBW_Fhat_rows"] == {
        "26898": [[26898, 660], [38433, -660]],
        "5739": [[5739, 660], [10647, 660]]}
    for row in n6["rows"]:
        assert [entry["full_raw_weight_columns_zero"] for entry in row["sectors"]] == [
            57415, 110271, 57415, 110271]
        assert row["unrestricted_control_exact"] in (["0", "-2640"], ["0", "1320"])
    assert records[N6_WEDGE]["exact_recursive_vs_720_permutation_checks"] == 4096
    assert records[N6_WEIGHTS]["n6_total_raw_columns_per_selected_row"] == 335372
    assert records[H5]["remaining_source_dimension_after_selected_h5_tests"] == 2
    # The two remaining source vectors are already reconstructed from full13
    # in the independent q1-extra audit, including the factor2 common scale.
    results = {}
    for branch in ("plus", "minus"):
        matrix = target["branch_residual_two_row_matrices"][branch]["matrix"]
        minor = determinant2(matrix)
        assert minor == target["branch_residual_two_row_matrices"][branch]["determinant"]
        assert minor == primary["branch_results"][branch]["determinant"] != 0
        assert matrix == primary["branch_results"][branch]["target_matrix"]
        assert primary["branch_results"][branch]["remaining_source_after_necessary_h7_rows"] == 0
        results[branch] = {"two_by_two_target_matrix": matrix,
                           "exact_determinant": minor,
                           "necessary_source_kernel_dimension": 0}
    assert records[FULL]["passed"] and records[H1]["passed"] and records[H3]["passed"]
    receipt = {
        "schema": "p06-grade16-h7-complete-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "branch_results": results,
        "complete_ambient_N6_raw_weight_row_zero_both": True,
        "strict_homogeneous_grade16_regular_G4_selected_selector_kernel_zero": True,
        "valid_offshell_or_changed_parent_inference": False,
        "scope": "Independent full N6 raw target-weight zero replay on both h7 rows, exact PBW row support and positive unrestricted controls, W6 720-permutation normalization, and independent h1/h3/h5 plus q1-extra target binders. The 2×2 h7 target determinants eliminate the two remaining constrained source directions in the complete strict homogeneous grade16 regular-G4 family by a necessary first-selector row. No mixed-grade, pole, image-only, changed-parent or off-shell conclusion.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [results[branch]["exact_determinant"] for branch in ("plus", "minus")])


if __name__ == "__main__":
    main()
