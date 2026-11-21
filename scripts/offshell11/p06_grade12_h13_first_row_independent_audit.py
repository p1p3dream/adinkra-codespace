#!/usr/bin/env python3
"""Independent exact h13 first-row necessary selector gate."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h13-first-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h13-first-row-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["remaining_necessary_source_dimension"] == 7
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT / path) == expected
    fourth = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-fourth-row-independent-audit.json").read_text())
    assert fourth["passed"] and fourth["necessary_remaining_dimension"] == 8
    target = json.loads((P06 / "actual-image-curvature-fourform-grade12-h13-row2452-independent-audit.json").read_text())
    assert target["passed"]
    for branch in ("plus", "minus"):
        row = [int(x) for x in target["branches"][branch]["projected_row"]]
        assert len(row) == 8 and any(row)
        assert target["branches"][branch]["post_h11_dimension"] == 8
    n12 = json.loads((P06 / "actual-image-curvature-fourform-grade12-h13-n12-row2452-independent-audit.json").read_text())
    assert n12["passed"] and [x["raw_target_weight_columns"] for x in n12["entries"]] == [13286, 25932, 13286, 25932]
    assert all(x["all_rows_zero"] for x in n12["entries"])
    assert n12["unrestricted_positive_control"]["exact_row_imaginary"] == 660
    lower = {}
    for degree, count in ((10, 335372), (8, 532214), (6, 335372),
                          (4, 78436), (2, 5138)):
        if degree == 10:
            name = "actual-image-curvature-fourform-grade12-h11-n10-row2452-independent-audit.json"
        else:
            name = f"actual-image-curvature-fourform-grade12-h11-lower-n{degree}-row2452-independent-audit.json"
        data = json.loads((P06 / name).read_text())
        assert data["passed"] and all(x["all_rows_zero"] for x in data["entries"])
        assert sum(x["raw_target_weight_columns"] for x in data["entries"]) == count
        lower[str(degree)] = count
    n0 = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json").read_text())
    row = next(x for x in n0["rows"] if x["unit_input_output"] == [2452, 1641])
    assert all(x["selected_Fhat_row"] == [0, 0] for x in row["sectors"])
    report = {
        "schema": "p06-grade12-h13-first-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "post_h11_dimension": 8,
        "independent_target_row_rank_both_branches": 1,
        "n12_full_raw_columns_zero": 78436,
        "lower_full_raw_columns_zero": lower,
        "necessary_remaining_dimension": 7,
        "scope": "Scoped necessary 8-to-7 reduction at selected h13 row2452 in homogeneous grade12 strict regular-G4 common-parameter class. Other h13 rows, higher heights and mixed grades remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
