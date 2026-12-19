#!/usr/bin/env python3
"""Independent exact three-row grade-twelve h13 necessary reduction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h13-third-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h13-third-row-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(name):
    data = json.loads((P06 / name).read_text())
    assert data["passed"], name
    return data


def determinant3(rows):
    a, b, c = rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["post_h11_source_dimension"] == 8
    assert primary["selected_rows"] == [[2452, 1641], [46241, 45673], [6169, 5739]]
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT / path) == expected
    prior = read("actual-image-curvature-fourform-grade12-h13-second-row-independent-audit.json")
    assert prior["necessary_remaining_dimension"] == 6
    independent_rows = [read(f"actual-image-curvature-fourform-grade12-h13-row{state}-independent-audit.json")
                        for state in (2452, 46241, 6169)]
    minors = {}
    for branch in ("plus", "minus"):
        vectors = [[int(value) for value in row["branches"][branch]["projected_row"]]
                   for row in independent_rows]
        assert all(len(row) == 8 for row in vectors)
        minor = determinant3([[row[i] for i in (3, 5, 6)] for row in vectors])
        assert minor != 0
        minors[branch] = str(minor)
    correction = {}
    for degree, count in ((12, 78436), (10, 335372), (8, 532214), (6, 335372), (4, 78436)):
        name = ("actual-image-curvature-fourform-grade12-h13-n12-row6169-independent-audit.json"
                if degree == 12 else
                f"actual-image-curvature-fourform-grade12-h11-{'n10' if degree == 10 else f'lower-n{degree}'}-row6169-independent-audit.json")
        data = read(name)
        assert all(entry["all_rows_zero"] for entry in data["entries"])
        assert sum(entry["raw_target_weight_columns"] for entry in data["entries"]) == count
        correction[str(degree)] = count
    n2 = read("actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json")
    assert all(entry["all_rows_zero"] and entry["unit_input_output"] == [6169, 5739]
               for entry in n2["entries"])
    assert sum(entry["raw_target_weight_columns"] for entry in n2["entries"]) == 5138
    correction["2"] = 5138
    n0 = read("actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json")
    row = next(entry for entry in n0["rows"] if entry["unit_input_output"] == [6169, 5739])
    assert all(entry["selected_Fhat_row"] == [0, 0] for entry in row["sectors"])
    correction["0"] = len(row["sectors"])
    report = {
        "schema": "p06-grade12-h13-third-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "independent_three_row_rank_both_branches": 3,
        "independent_basis_minors": minors,
        "note": "Independent primitive residual basis differs from producer integer normalization; both exact minors are nonzero.",
        "third_row_raw_correction_zero_columns": correction,
        "post_h11_dimension": 8,
        "necessary_remaining_dimension": 5,
        "scope": "Scoped necessary 8-to-5 reduction on three h13 rows in homogeneous grade12 strict regular-G4 common-parameter class. Higher heights, mixed grades and off-shell existence remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
