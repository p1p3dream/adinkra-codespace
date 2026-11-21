#!/usr/bin/env python3
"""Independent exact h5 source-rank and ambient-correction binder."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json"
FULL = P06 / "actual-image-curvature-fourform-grade16-full13-stream-rank.json"
GEOMETRIC = P06 / "actual-image-curvature-fourform-grade16-h5-geometric-independent-audit.json"
N4_UNINDEXED = P06 / "actual-image-curvature-fourform-grade16-h5-n4-early-hit.json"
N4_CONTROLS = P06 / "actual-image-curvature-fourform-grade16-h5-n4-controls-independent-audit.json"
N0 = P06 / "actual-image-curvature-fourform-grade16-h5-n0-correction-rows.json"
N2_FIRST_TWO = P06 / "actual-image-selector-n2-weight-rows-independent-audit.json"
N2_THIRD = P06 / "actual-image-curvature-fourform-grade16-h5-27031-n2-independent-audit.json"
W4 = P06 / "actual-image-selector-n4-radial-wedge-independent-audit.json"
OUT = P06 / "actual-image-curvature-fourform-grade16-h5-complete-independent-audit.json"
EXPECTED = [13286, 25932, 13286, 25932]
SELECTED = ((54817, 26898), (5864, 27070), (27031, 5739))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main():
    primary = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    geometric = json.loads(GEOMETRIC.read_text())
    unindexed = json.loads(N4_UNINDEXED.read_text())
    controls = json.loads(N4_CONTROLS.read_text())
    n0 = json.loads(N0.read_text())
    n2a = json.loads(N2_FIRST_TWO.read_text())
    n2b = json.loads(N2_THIRD.read_text())
    w4 = json.loads(W4.read_text())
    assert all(x["passed"] for x in (primary, full, geometric, unindexed,
                                       controls, n0, n2a, n2b, w4))
    assert not primary["valid_full_grade16_selector_inference"]
    assert unindexed["full_raw_target_weight_basis_zero"]
    first = [x for x in unindexed["entries"] if "sector" in x]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in first] == EXPECTED
    assert all(x["first_nonzero_raw_weight_basis"] is None for x in first)
    assert unindexed["entries"][-1]["unrestricted_physical_tensor_positive_control"]
    assert controls["entries"][0]["replayed_exact_row"] == ["0", "2640"]
    assert controls["entries"][1]["replayed_exact_row"] == ["0", "330"]
    assert controls["entries"][2]["replayed_exact_row"] == ["0", "-1320"]
    for index in (1, 2, 3):
        path = P06 / f"actual-image-curvature-fourform-grade16-h5-n4-indexed-row{index}.json"
        row = json.loads(path.read_text())
        assert row["passed"] and row["full_raw_target_weight_basis_zero"]
        assert [x["target_weight_columns_scanned_until_first_hit"]
                for x in row["entries"] if "sector" in x] == EXPECTED
        assert all(x["first_nonzero_raw_weight_basis"] is None
                   for x in row["entries"] if "sector" in x)
    assert w4["exact_recursive_vs_24_permutation_checks"] == 1820 * 256
    assert all(row["unit_input_output"] == list(pair)
               for row, pair in zip(n0["rows"], SELECTED))
    assert all(sector["Fhat_row"] == ["0", "0"]
               for row in n0["rows"] for sector in row["sectors"])
    for pair in SELECTED[:2]:
        entries = [entry for entry in n2a["entries"]
                   if entry["unit_input_output"] == list(pair)]
        assert len(entries) == 4 and all(entry["all_rows_zero"] for entry in entries)
    assert len(n2b["entries"]) == 4
    assert all(entry["unit_input_output"] == list(SELECTED[2]) and entry["all_rows_zero"]
               for entry in n2b["entries"])
    results = {}
    for branch in ("plus", "minus"):
        kernel = full["branch_results"][branch]["integer_kernel_basis"]
        matrix = [[sum(source_row[j] * vector[column]
                       for j, column in enumerate((1, 3, 5)))
                   for vector in kernel[:5]]
                  for source_row in geometric["target_rows"]]
        expected = primary["branch_results"][branch]
        assert matrix == expected["matrix"]
        minor = determinant3([row[:3] for row in matrix])
        assert minor == expected["minor_K0_K1_K2"] == 109912892075596051944302293549056000
        for vector in expected["kernel_basis_in_K0_to_K4"]:
            assert all(sum(a*b for a, b in zip(row, vector)) == 0 for row in matrix)
        assert len(expected["kernel_basis_in_K0_to_K4"]) == 2
        results[branch] = {"three_by_five_matrix": matrix,
                           "minor_K0_K1_K2": minor,
                           "necessary_kernel_basis": expected["kernel_basis_in_K0_to_K4"]}
    receipt = {
        "schema": "p06-grade16-h5-complete-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "unindexed_first_row_sha256": sha(N4_UNINDEXED),
        "branch_results": results,
        "ambient_h4_correction_rows_zero": True,
        "remaining_source_dimension_after_selected_h5_tests": 2,
        "valid_full_grade16_selector_inference": False,
        "scope": "Independent exact rank/nullspace replay from sealed geometric rows and source kernel, plus all three indexed N4 raw-weight scans, a separate unindexed complete first-row replay, W4 all-state normalization, sN2/s²N0 zero rows and nonzero unrestricted controls. Only selected h5 necessary conditions are established; h7 and full selector remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, FULL, GEOMETRIC, N4_UNINDEXED,
                                      N4_CONTROLS, N0, N2_FIRST_TWO, N2_THIRD, W4)
                         } | {str((P06 / f"actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json").relative_to(ROOT)):
                              sha(P06 / f"actual-image-curvature-fourform-grade16-h5-n4-indexed-row{i}.json")
                              for i in (1, 2, 3)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [results[b]["minor_K0_K1_K2"] for b in ("plus", "minus")])


if __name__ == "__main__":
    main()
