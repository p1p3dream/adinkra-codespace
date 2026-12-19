#!/usr/bin/env python3
"""Independent grade12 h11 two-row necessary-gate binder."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-h11-second-row-necessary-reduction.json"
RAW = BASE / "actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json"
TARGET_AUDIT = BASE / "actual-image-curvature-fourform-grade12-h11-additional-target-independent-audit.json"
FIRST = BASE / "actual-image-curvature-fourform-grade12-h11-first-row-independent-audit.json"
NAMES = {
    "n10": "actual-image-curvature-fourform-grade12-h11-n10-row46241-independent-audit.json",
    "n8": "actual-image-curvature-fourform-grade12-h11-lower-n8-row46241-independent-audit.json",
    "n6": "actual-image-curvature-fourform-grade12-h11-lower-n6-row46241-independent-audit.json",
    "n4": "actual-image-curvature-fourform-grade12-h11-lower-n4-row46241-independent-audit.json",
    "n2": "actual-image-curvature-fourform-grade12-h3-new-rows-n2-independent-audit.json",
    "n0": "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade12-h11-second-row-independent-audit.json"
ROW = [46241, 45673]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {name: BASE / filename for name, filename in NAMES.items()}
    primary = json.loads(PRIMARY.read_text())
    raw = json.loads(RAW.read_text())
    target = json.loads(TARGET_AUDIT.read_text())
    first = json.loads(FIRST.read_text())
    corrections = {name: json.loads(path.read_text()) for name, path in paths.items()}
    assert all(item["passed"] for item in (primary, raw, target, first, *corrections.values()))
    assert primary["selected_rows"] == [[27031, 5739], ROW]
    assert first["remaining_necessary_source_dimension"] == 11
    assert target["branches"]["plus"]["post_h9_dimension"] == 12
    assert target["branches"]["minus"]["post_h9_dimension"] == 12
    minors = {}
    for branch in ("plus", "minus"):
        row1 = [int(x) for x in raw["branches"][branch]["projected_rows"][1]]
        row2 = [int(x) for x in raw["branches"][branch]["projected_rows"][4]]
        assert len(row1) == len(row2) == 12
        minor = row1[0] * row2[10] - row1[10] * row2[0]
        assert minor == int(primary["two_by_two_minors"][branch]) != 0
        minors[branch] = str(minor)
    counts = {"n10": [57415, 110271, 57415, 110271],
              "n8": [91345, 174762, 91345, 174762],
              "n6": [57415, 110271, 57415, 110271],
              "n4": [13286, 25932, 13286, 25932]}
    for name in ("n10", "n8", "n6", "n4"):
        assert [item["raw_target_weight_columns"] for item in corrections[name]["entries"]] == counts[name]
        assert all(item["all_rows_zero"] for item in corrections[name]["entries"])
    assert any(item["unit_input_output"] == ROW and item["all_rows_zero"]
               for item in corrections["n2"]["entries"])
    n0 = next(item for item in corrections["n0"]["rows"] if item["unit_input_output"] == ROW)
    assert len(n0["sectors"]) == 2 and all(item["selected_Fhat_row"] == [0, 0] for item in n0["sectors"])
    assert primary["post_h9_source_dimension"] == 12
    assert primary["selected_target_rank"] == 2
    assert primary["remaining_necessary_source_dimension"] == 10
    report = {
        "schema": "p06-grade12-h11-second-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "post_h9_source_dimension": 12,
        "two_row_target_rank_both_branches": 2,
        "two_by_two_minors": minors,
        "ambient_h10_correction_sectors_zero_on_second_row": list(NAMES),
        "remaining_necessary_source_dimension": 10,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, RAW, TARGET_AUDIT, FIRST, *paths.values())},
        "scope": "Independent two-row rank and complete ambient h10 correction binder for homogeneous grade12 strict regular-G4 sources on common A'. Necessary 12→10 reduction only; other h11 rows and full selector remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
