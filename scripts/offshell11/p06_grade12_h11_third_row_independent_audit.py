#!/usr/bin/env python3
"""Independent exact three-row h11 rank and correction receipt join."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade12-h11-third-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h11-third-row-independent-audit.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows: list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in rows]
    pivot = 0
    for col in range(len(a[0])):
        nonzero = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if nonzero is None:
            continue
        a[pivot], a[nonzero] = a[nonzero], a[pivot]
        q = a[pivot][col]
        a[pivot] = [v / q for v in a[pivot]]
        for i in range(len(a)):
            if i != pivot and a[i][col]:
                q = a[i][col]
                a[i] = [u - q * v for u, v in zip(a[i], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def det3(a: list[list[int]]) -> int:
    return sum((1 if j % 2 == 0 else -1) * a[0][j] *
               (a[1][(j + 1) % 3] * a[2][(j + 2) % 3] -
                a[1][(j + 2) % 3] * a[2][(j + 1) % 3])
               for j in range(3))


def main() -> None:
    p = json.loads(PRODUCER.read_text())
    assert p["passed"] and p["post_h9_source_dimension"] == 12
    assert p["selected_rows"] == [[27031, 5739], [46241, 45673], [2452, 1641]]
    for name, expected in p["input_sha256"].items():
        assert digest(ROOT / name) == expected
    raw = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json").read_text())
    correction_names = {
        "n10": "actual-image-curvature-fourform-grade12-h11-n10-row2452-independent-audit.json",
        "n8": "actual-image-curvature-fourform-grade12-h11-lower-n8-row2452-independent-audit.json",
        "n6": "actual-image-curvature-fourform-grade12-h11-lower-n6-row2452-independent-audit.json",
        "n4": "actual-image-curvature-fourform-grade12-h11-lower-n4-row2452-independent-audit.json",
        "n2": "actual-image-curvature-fourform-grade12-h11-lower-n2-row2452-independent-audit.json",
        "n0": "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json",
    }
    corr = {k: json.loads((P06 / v).read_text()) for k, v in correction_names.items()}
    assert all(v["passed"] for v in corr.values())
    expected_counts = {"n10": [57415, 110271, 57415, 110271],
                       "n8": [91345, 174762, 91345, 174762],
                       "n6": [57415, 110271, 57415, 110271],
                       "n4": [13286, 25932, 13286, 25932],
                       "n2": [None] * 4}
    for sector, counts in expected_counts.items():
        entries = corr[sector]["entries"]
        assert len(entries) == 4 and all(e["all_rows_zero"] for e in entries)
        if sector != "n2":
            assert [e["raw_target_weight_columns"] for e in entries] == counts
    assert all(e["selected_Fhat_row"] == [0, 0] for e in
               next(r for r in corr["n0"]["rows"] if r["unit_input_output"] == [2452, 1641])["sectors"])
    second = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-second-row-independent-audit.json").read_text())
    assert second["passed"] and second["remaining_necessary_source_dimension"] == 10
    minors = {}
    for branch in ("plus", "minus"):
        rows = [[int(x) for x in raw["branches"][branch]["projected_rows"][i]] for i in (1, 4, 2)]
        assert all(len(row) == 12 for row in rows)
        assert rank(rows) == 3
        minor = det3([[row[j] for j in (0, 3, 10)] for row in rows])
        assert minor and minor == int(p["three_by_three_minors"][branch])
        minors[branch] = str(minor)
    report = {
        "schema": "p06-grade12-h11-third-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": digest(PRODUCER),
        "independent_exact_rank_both_branches": 3,
        "independent_minors": minors,
        "post_h9_dimension": 12,
        "necessary_remaining_dimension": 9,
        "third_row_ambient_h10_zero_sectors": list(correction_names),
        "scope": "Necessary 12-to-9 reduction on the three selected h11 rows in the homogeneous grade12 strict regular-G4 common-parameter class only. Fourth row and higher heights remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
