#!/usr/bin/env python3
"""Bind five exact grade-ten h8 target rows and complete h7 correction zeros."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json",
    "actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-full-target-preflight-v2.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json",
    "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n7-two-row-indexed-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n7-first-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n7-second-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-new-row-unrestricted-controls-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n1-row5864-10390-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n3-row5864-10390-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n5-row5864-10390-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-n1-row5864-27070-independent-audit-v1.json",
    "actual-image-selector-grade18-h4-n3-second-row-independent-audit.json",
    "actual-image-selector-grade14-h6-n5-third-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json"
ROWS = [[54817,26898],[27031,5739],[2452,1641],[5864,10390],[5864,27070]]
EXPECTED = {1:[24,63,63,135,351],
            3:[1197,2447,2447,4791,13602],
            5:[9560,18681,18681,35808,103949],
            7:[24770,47835,47835,91077,266226]}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_independent_rows(item, row, n):
    assert item["passed"]
    if "entries" in item:
        entries = item["entries"]
        assert [e["raw_target_weight_columns"] for e in entries] == EXPECTED[n]
        assert all(e["all_rows_zero"] and e["unit_input_output"] == row for e in entries)
    else:
        assert n == 1 and item["total_raw_target_weight_columns_per_row"] == 636
        assert [item["rows"][0]["input"], item["rows"][0]["output"]] == row
        assert item["rows"][0]["raw_weight_counts"] == EXPECTED[1]


def main():
    assert not OUT.exists()
    paths = [BASE / name for name in NAMES]
    data = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in data)
    h6, h6_ind, raw, raw_ind, three_ind, n7_prod, n7_1, n7_2, controls = data[:9]
    assert raw["selected_rows"] == ROWS
    assert n7_prod["full_raw_target_weight_basis_zero"]
    assert n7_prod["selected_rows"] == ROWS[3:]
    assert controls["passed"]
    assert [e["target_weight_columns_scanned_until_first_hit"] for e in n7_prod["entries"]] == EXPECTED[7]
    for audit,row in ((n7_1,ROWS[3]),(n7_2,ROWS[4])):
        check_independent_rows(audit,row,7)
    for audit,row,n in (
        (data[9],ROWS[3],1),(data[10],ROWS[3],3),(data[11],ROWS[3],5),
        (data[12],ROWS[4],1),(data[13],ROWS[4],3),(data[14],ROWS[4],5),
    ):
        check_independent_rows(audit,row,n)
    idx = raw["nine_source_indices"]
    assert idx == [1,2,3,16,17,18,30,35,37]
    T = [[Fraction(x) for x in row] for row in raw["nine_source_raw_target_matrix"]]
    assert len(T) == 5 and all(len(row) == 9 for row in T)
    branches = {}
    for sign in ("plus","minus"):
        basis = [[Fraction(x) for x in row]
                 for row in h6["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 22 and rank(basis,38) == 22
        projected = [[sum(row[k]*basis[j][idx[k]] for k in range(9))
                      for j in range(22)] for row in T]
        assert rank(projected,22) == 5
        residual = [[Fraction(x) for x in row]
                    for row in raw["branches"][sign]["raw_target_kernel_basis"]]
        assert len(residual) == 17 and rank(residual,38) == 17
        assert all(sum(T[i][k]*v[idx[k]] for k in range(9)) == 0
                   for i in range(5) for v in residual)
        branches[sign] = {
            "certified_post_h6_source_dimension": 22,
            "full_five_row_target_rank": 5,
            "complete_same_row_h7_correction_zero": True,
            "necessary_remaining_dimension": 17,
            "remaining_source_basis": [[str(x) for x in row] for row in residual],
        }
    receipt = {
        "schema": "p06-grade10-h8-five-row-necessary-binder-v1",
        "passed": True,
        "status": "producer_pending_independent_binder_audit",
        "scope": "Exact five selected h8 necessary rows on the complete strict regular-G4 grade10 post-h6 C_sigma source plane at common A'=w1 wedge B. Independent full N7/N5/N3/N1 raw type768 correction-zero replays cover both new rows, with earlier three rows bound by their independently sealed h8 binder. Both branches have five target equations and 22-to-17 necessary source reduction. Later heights, full selector, mixed grades, poles and changed parents remain open.",
        "selected_rows": ROWS,
        "h8_nine_source_indices": idx,
        "complete_h7_ambient_correction": "N7+sN5+s^2N3+s^3N1",
        "raw_target_weight_columns_per_new_row": {str(n):sum(EXPECTED[n]) for n in (1,3,5,7)},
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
