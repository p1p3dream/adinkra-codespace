#!/usr/bin/env python3
"""Independent binder for grade14 h10 two-row ambient first-selector gate."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-obstruction.json"
TARGET = BASE / "actual-image-curvature-fourform-grade14-h10-dual-conditional-independent-audit.json"
TARGET_ROWS = BASE / "actual-image-curvature-fourform-grade14-h10-conditional-target-rank2.json"
H8 = BASE / "actual-image-curvature-fourform-grade14-h8-three-row-necessary-independent-audit.json"
N9 = [BASE / f"actual-image-selector-grade14-h10-n9-{name}-independent-audit.json"
      for name in ("sixth", "seventh")]
OUT = BASE / "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary, target, rows, h8 = [json.loads(path.read_text()) for path in
                                 (PRIMARY, TARGET, TARGET_ROWS, H8)]
    scans = [json.loads(path.read_text()) for path in N9]
    assert all(x["passed"] for x in (primary, target, rows, h8, *scans))
    assert h8["branches"]["plus"]["remaining_dimension"] == 2
    assert h8["branches"]["minus"]["remaining_dimension"] == 2
    for scan, label in zip(scans, ("sixth", "seventh")):
        assert label in scan["schema"] and scan["passed"]
        assert sum(x["raw_target_weight_columns"] for x in scan["entries"]) == 477743
        assert all(x["all_rows_zero"] for x in scan["entries"])
    assert primary["N9_raw_target_weight_columns_per_row"] == 477743
    assert primary["complete_h9_ambient_correction"] == "N9 + s*N7 + s²*N5 + s³*N3 + s⁴*N1"
    branch_result = {}
    for branch in ("plus", "minus"):
        table = rows["branches"][branch]["rows"]
        assert [(table[i]["input"], table[i]["output"]) for i in range(2)] == [
            (2452, 1641), (27031, 5739)]
        a, b = table[0]["conditional_two_source_values"]
        c, d = table[1]["conditional_two_source_values"]
        det = a * d - b * c
        assert det != 0
        assert det == primary["branches"][branch]["h10_selected_two_row_determinant"]
        assert det == target["branches"][branch]["conditional_two_source_minor"]
        assert primary["branches"][branch]["after_h8_dimension"] == 2
        assert primary["branches"][branch]["necessary_remaining_dimension"] == 0
        branch_result[branch] = {"selected_determinant": det, "necessary_dimension": 0}
    result = {"schema": "p06-grade14-h10-two-row-necessary-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "independent_n9_sha256": {str(path.relative_to(ROOT)): sha(path) for path in N9},
              "independent_h8_sha256": sha(H8), "independent_target_sha256": sha(TARGET),
              "N9_raw_target_weight_columns_each_row": 477743,
              "branches": branch_result,
              "scope": "Complete homogeneous grade14 strict regular-G4 constrained source family has no selector-compatible line on the common physical84 highest input, by necessary h0 through h10 rows. This does not address mixed grades, poles, image-only descent, changed parents, or full off-shell existence."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_result)


if __name__ == "__main__":
    main()
