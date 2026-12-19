#!/usr/bin/env python3
"""Bind the grade-eight h7 row 0 to 296 to complete source and correction checks."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-row0-296-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(name, paths):
    path = BASE / name
    paths.append(path)
    data = json.loads(path.read_text())
    assert data["passed"]
    return data


def vector(data):
    assert data["source_channels_checked"] == 47
    row = [Fraction(0)] * 47
    for index, value in data["nonzero_source_values"]:
        row[index] = Fraction(value)
    return row


def main():
    assert not OUT.exists()
    paths = []
    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json", paths)
    h5_binder = load("actual-image-curvature-fourform-grade8-h5-full47-corrected-binder-v1.json", paths)
    h7 = load("actual-image-curvature-fourform-grade8-h7-row0-296-full47-dual-probe-h7-v1.json", paths)
    partial = load("actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json", paths)
    n6 = load("actual-image-curvature-fourform-grade8-h7-row0-296-n6-full-weight-screen-v1.json", paths)
    n4 = load("actual-image-curvature-fourform-grade8-h5-input0-output296-n4-indexed-v1.json", paths)
    n4_audit = load("actual-image-curvature-fourform-grade8-h5-input0-output296-n4-independent-v1.json", paths)
    lower = load("actual-image-curvature-fourform-grade8-h3-row0-296-first-necessary-independent-v2.json", paths)
    assert h5_binder["selected_necessary_source_dimensions_after_h3"][-1] == 23
    assert h7["radical_height"] == 7 and h7["literal_row"] == [0, 296]
    assert n6["row"] == [0, 296] and n6["full_raw_target_weight_basis_zero"]
    assert [entry["target_weight_columns_scanned_until_first_hit"]
            for entry in n6["entries"]] == [57415, 110271, 57415, 110271]
    assert all(entry["first_nonzero_raw_weight_basis"] is None for entry in n6["entries"])
    assert n4["literal_row"] == [0, 296] and n4["full_raw_target_weight_basis_zero"]
    assert all(entry["all_rows_zero"] for entry in n4_audit["entries"])
    assert lower["N2_complete_raw_target_weight_columns"] == 5138
    assert lower["N0_type768_complex_columns_checked"] == 24

    h1 = vector(load("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json", paths))
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json", paths)))
    for index in range(1, 4):
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json", paths)))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json", paths)))
    for index in range(1, 8):
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json", paths)))
    h7_row = vector(h7)
    for item in partial["rows"]:
        expected = Fraction(dict(item["full_output_numerator"]).get(296, 0),
                            item["denominator"])
        assert h7_row[item["source_index"]] == expected
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        assert exact_rank(C + [h1] + h3 + h5) == 24
        assert exact_rank(C + [h1] + h3 + h5 + [h7_row]) == 25
        branch_ranks[branch] = [24, 25]
    result = {
        "schema": "p06-grade8-h7-row0-296-full47-necessary-binder-v1",
        "passed": True,
        "literal_row": [0, 296],
        "source_channels_checked": 47,
        "N6_raw_target_weight_columns_checked": 335372,
        "N4_raw_target_weight_columns_checked": 78436,
        "N2_raw_target_weight_columns_checked": 5138,
        "N0_type768_complex_columns_checked": 24,
        "ranks_by_branch_after_h5": branch_ranks,
        "selected_necessary_source_dimension_after_h7_row": 22,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "One complete full-47 source row with exact raw N6, N4, N2, N0 correction vanishing. The N6 check has one implementation; independent N6 replay, full h7 selector, other grades and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
