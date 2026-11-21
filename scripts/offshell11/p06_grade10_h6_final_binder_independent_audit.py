#!/usr/bin/env python3
"""Independent exact binder for the grade10 h6 three-row necessary reduction."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_post_h4_c_intersection_independent_audit import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json"
RAW = P06 / "actual-image-curvature-fourform-grade10-h6-raw-three-row-independent-audit-v1.json"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
POST_AUDIT = P06 / "actual-image-curvature-fourform-grade10-post-h4-producer-independent-audit-v1.json"
CONTROLS = P06 / "actual-image-curvature-fourform-grade10-h6-n5-unrestricted-controls-independent-v1.json"
LOWER = P06 / "actual-image-curvature-fourform-grade10-h6-lower-n3-n1-independent-binder-v1.json"
N5 = [P06 / f"actual-image-curvature-fourform-grade10-h6-n5-{name}-full-independent-audit-v1.json"
      for name in ("first", "second", "third")]
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary, raw, post, post_audit, controls, lower = [json.loads(path.read_text())
        for path in (PRIMARY, RAW, POST, POST_AUDIT, CONTROLS, LOWER)]
    n5 = [json.loads(path.read_text()) for path in N5]
    assert all(x["passed"] for x in [primary, raw, post, post_audit,
                                     controls, lower, *n5])
    for name, digest in primary["input_sha256"].items():
        assert sha(ROOT / name) == digest
    assert primary["selected_rows"] == lower["literal_rows"] == [
        x["literal_row"] for x in controls["entries"]]
    assert primary["selected_rows"] == [
        [54817, 26898], [6169, 5739], [46241, 27058]]
    assert (primary["N1_raw_weight_columns_per_row"],
            primary["N3_raw_weight_columns_per_row"],
            primary["N5_raw_weight_columns_per_row"]) == (636, 24484, 186679)
    sectors = [9560, 18681, 18681, 35808, 103949]
    assert sum(sectors) == 186679
    for i, receipt in enumerate(n5):
        assert len(receipt["entries"]) == 5
        assert [x["raw_target_weight_columns"] for x in receipt["entries"]] == sectors
        assert all(x["unit_input_output"] == primary["selected_rows"][i] and x["all_rows_zero"]
                   for x in receipt["entries"])
        assert int(controls["entries"][i]["exact_unrestricted_row"][0]) != 0
    assert lower["all_three_lower_rows_zero"]
    checks = {}
    h6 = [4, 5, 6, 7, 22, 23, 32]
    matrix = raw["raw_three_by_seven_matrix"]
    assert rank(matrix) == 3
    for branch in ("plus", "minus"):
        parent = [[Fraction(x) for x in row]
                  for row in post["branches"][branch]["post_h4_basis"]]
        remaining = [[Fraction(x) for x in row]
                     for row in primary["branches"][branch]["remaining_source_basis"]]
        assert len(parent) == 25 and rank(parent) == 25
        assert len(remaining) == 22 and all(len(row) == 38 for row in remaining)
        assert rank(remaining) == 22
        assert rank(parent + remaining) == 25
        for vector in remaining:
            assert all(sum(row[k] * vector[h6[k]] for k in range(7)) == 0
                       for row in matrix)
        assert primary["branches"][branch]["post_h4_dimension"] == 25
        assert primary["branches"][branch]["h6_three_row_rank"] == 3
        assert primary["branches"][branch]["necessary_remaining_dimension"] == 22
        checks[branch] = {"post_h4_dimension": 25,
                          "three_independent_h6_relations": 3,
                          "necessary_residual_dimension": 22,
                          "producer_basis_exactly_in_parent_kernel": True}
    paths = [PRIMARY, RAW, POST, POST_AUDIT, CONTROLS, LOWER, *N5]
    out = {
        "schema": "p06-grade10-h6-final-binder-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "branches": checks,
        "complete_ambient_h5_correction": "N5+sN3+s^2N1",
        "raw_weight_columns_checked_per_literal_row": {"N5": 186679,
                                                   "N3": 24484, "N1": 636},
        "scope": "For the complete38 strict regular source at normalized nonnull p=z and common A', exact first-height h6 selected rows give three necessary equations on post-h4 C-constrained25D source, leaving22D in both branches. Complete ambient h5 raw type768 corrections vanish on these rows, with unrestricted positive controls. Later heights, null selector, poles, image-only descent and off-shell existence remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
