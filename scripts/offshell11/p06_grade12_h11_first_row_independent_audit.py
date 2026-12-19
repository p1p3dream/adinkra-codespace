#!/usr/bin/env python3
"""Independent grade12 h11 first-row necessary-gate binder."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "primary": "actual-image-curvature-fourform-grade12-h11-first-row-necessary-reduction.json",
    "manifest": "actual-image-curvature-fourform-grade12-h11-twelve-formal-source-manifest.json",
    "target": "actual-image-curvature-fourform-grade12-h11-twelve-target-independent-audit.json",
    "raw": "actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json",
    "n10": "actual-image-curvature-fourform-grade12-h11-n10-row2-independent-audit.json",
    "n10_primary": "actual-image-curvature-fourform-grade12-h11-n10-indexed-row2.json",
    "n8": "actual-image-curvature-fourform-grade12-h9-n8-row2-independent-audit.json",
    "n6": "actual-image-curvature-fourform-grade16-h7-n6-full-independent-audit.json",
    "n4": "actual-image-curvature-fourform-grade16-h5-complete-independent-audit.json",
    "n2": "actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json",
    "n0": "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade12-h11-first-row-independent-audit.json"
ROW = [27031, 5739]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {name: BASE / path for name, path in FILES.items()}
    data = {name: json.loads(path.read_text()) for name, path in paths.items()}
    assert all(value["passed"] for value in data.values())
    manifest = data["manifest"]
    assert len(manifest["entries"]) == 12
    heights = []
    for item in manifest["entries"]:
        assert item["height"] == item["radical_degree"] + 2 * item["s_order"] == 11
        payload = ROOT / item["formal_payload"]
        assert sha(payload) == item["formal_payload_sha256"]
        heights.append((item["name"], item["radical_degree"], item["s_order"]))

    target = data["target"]
    raw = data["raw"]
    assert raw["selected_rows"][1] == ROW
    for branch in ("plus", "minus"):
        independent = target["branches"][branch]
        assert independent["post_h9_dimension"] == 12
        assert independent["first_row_zero_on_residual"]
        assert independent["two_selected_h11_raw_row_rank"] == 1
        assert Fraction(independent["second_row_first_nonzero"]) != 0
        saved = raw["branches"][branch]
        assert saved["post_h9_source_dimension"] == 12
        assert any(int(value) for value in saved["projected_rows"][1])

    expected = {"n10": [57415, 110271, 57415, 110271],
                "n8": [91345, 174762, 91345, 174762],
                "n6": [57415, 110271, 57415, 110271],
                "n2": [836, 1733, 836, 1733]}
    for name in ("n10", "n8", "n2"):
        entries = data[name]["entries"]
        assert [entry["raw_target_weight_columns"] for entry in entries] == expected[name]
        if name == "n10":
            assert all(entry["all_rows_zero"] for entry in entries)
            assert data[name]["input_sha256"][str(paths["n10_primary"].relative_to(ROOT))] == sha(paths["n10_primary"])
            saved = [entry for entry in data["n10_primary"]["entries"] if "sector" in entry]
            assert all([entry["unit_input"], entry["unit_output"]] == ROW and
                       entry["first_nonzero_raw_weight_basis"] is None for entry in saved)
        else:
            assert all(entry["unit_input_output"] == ROW and entry["all_rows_zero"]
                       for entry in entries)
    n6_rows = [item for item in data["n6"]["rows"] if item["unit_input_output"] == ROW]
    assert len(n6_rows) == 1
    assert [item["full_raw_weight_columns_zero"] for item in n6_rows[0]["sectors"]] == expected["n6"]
    assert data["n4"]["ambient_h4_correction_rows_zero"]
    n0_rows = [item for item in data["n0"]["rows"] if item["unit_input_output"] == ROW]
    assert len(n0_rows) == 1 and len(n0_rows[0]["sectors"]) == 2
    assert all(item["selected_Fhat_row"] == [0, 0] for item in n0_rows[0]["sectors"])
    assert data["primary"]["post_h9_source_dimension"] == 12
    assert data["primary"]["first_h11_selected_row_target_rank"] == 1
    assert data["primary"]["remaining_necessary_source_dimension"] == 11
    assert data["primary"]["valid_full_grade12_selector_inference"] is False
    report = {
        "schema": "p06-grade12-h11-first-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(paths["primary"]),
        "common_source_h11_jet_count": len(heights),
        "jet_radical_s_orders": [[name, radical, order] for name, radical, order in heights],
        "post_h9_source_dimension": 12,
        "selected_h11_row_rank_both_branches": 1,
        "ambient_h10_correction_sectors_zero": ["N10", "sN8", "s²N6", "s³N4", "s⁴N2", "s⁵N0"],
        "remaining_necessary_source_dimension": 11,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths.values()},
        "scope": "Independent binding of h11 source-jet heights, separately recomputed raw target rank1 on the post-h9 12D source, and full ambient h10 correction zeros on literal row27031→5739. This is only a homogeneous grade12 strict regular-G4 common-A' necessary gate; other h11 rows and full selector remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
