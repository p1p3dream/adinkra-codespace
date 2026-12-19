#!/usr/bin/env python3
"""Independent exact fourth-row h11 necessary reduction."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h11-fourth-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h11-fourth-row-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows: list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in rows]
    r = 0
    for j in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        q = a[r][j]
        for i in range(r + 1, len(a)):
            if a[i][j]:
                t = a[i][j] / q
                a[i] = [u - t * v for u, v in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def bareiss_det(a: list[list[int]]) -> int:
    a = [row[:] for row in a]
    prev = 1
    sign = 1
    for k in range(len(a) - 1):
        if not a[k][k]:
            p = next(i for i in range(k + 1, len(a)) if a[i][k])
            a[k], a[p] = a[p], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, len(a)):
            for j in range(k + 1, len(a)):
                value = a[i][j] * pivot - a[i][k] * a[k][j]
                assert value % prev == 0
                a[i][j] = value // prev
            a[i][k] = 0
        prev = pivot
    return sign * a[-1][-1]


def main() -> None:
    p = json.loads(PRIMARY.read_text())
    assert p["passed"] and p["post_h9_source_dimension"] == 12
    assert p["selected_rows"] == [[27031, 5739], [2452, 1641],
                                   [46241, 45673], [6169, 5739]]
    for path, expected in p["input_sha256"].items():
        assert sha(ROOT / path) == expected
    third = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-third-row-independent-audit.json").read_text())
    assert third["passed"] and third["necessary_remaining_dimension"] == 9
    zeros = {}
    for sector, count in (("n10", 335372), ("n8", 532214),
                          ("n6", 335372), ("n4", 78436)):
        path = P06 / f"actual-image-curvature-fourform-grade12-h11-{'lower-' if sector != 'n10' else ''}{sector}-row6169-independent-audit.json"
        data = json.loads(path.read_text())
        assert data["passed"]
        assert sum(e["raw_target_weight_columns"] for e in data["entries"]) == count
        assert all(e["all_rows_zero"] and
                   ("unit_input_output" not in e or e["unit_input_output"] == [6169, 5739])
                   for e in data["entries"])
        assert data["unrestricted_positive_control"]["exact_row_imaginary"] != 0
        zeros[sector] = count
    n2 = json.loads((P06 / "actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json").read_text())
    assert n2["passed"]
    n0 = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json").read_text())
    row = next(r for r in n0["rows"] if r["unit_input_output"] == [6169, 5739])
    assert all(e["selected_Fhat_row"] == [0, 0] for e in row["sectors"])
    raw = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json").read_text())
    minors = {}
    for branch in ("plus", "minus"):
        rows = [[int(x) for x in raw["branches"][branch]["projected_rows"][i]]
                for i in (1, 2, 4, 5)]
        assert all(len(row) == 12 for row in rows)
        assert rank(rows) == 4
        minor = bareiss_det([[row[j] for j in (0, 3, 10, 11)] for row in rows])
        assert minor == int(p["four_by_four_minors"][branch]) and minor
        minors[branch] = str(minor)
    out = {
        "schema": "p06-grade12-h11-fourth-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "independent_exact_rank_both_branches": 4,
        "independent_minors": minors,
        "fourth_row_raw_zero_columns": zeros,
        "fourth_row_n2_n0_zero": True,
        "post_h9_dimension": 12,
        "necessary_remaining_dimension": 8,
        "scope": "Necessary 12-to-8 reduction on four selected h11 rows in the homogeneous grade12 strict regular-G4 common-parameter class only. Higher heights and other classes remain open.",
    }
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
