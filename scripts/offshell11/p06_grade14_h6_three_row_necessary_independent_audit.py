#!/usr/bin/env python3
"""Independent exact binder for the three grade-14 h6 necessary rows."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json"
TARGET = BASE / "actual-image-curvature-fourform-grade14-h6-three-clean-target-rows.json"
FULL = BASE / "actual-image-curvature-fourform-grade14-full20-rank.json"
PREV = BASE / "actual-image-curvature-fourform-grade14-h4-necessary-reduction.json"
N5 = [BASE / f"actual-image-selector-grade14-h6-n5-indexed-row{i}.json" for i in (2, 3, 4)]
AUDITS = [BASE / "actual-image-selector-grade14-h6-n5-third-independent-audit.json",
          BASE / "actual-image-selector-grade14-h6-n5-fourth-independent-audit.json"]
WEDGE = BASE / "actual-image-selector-n5-radial-wedge-independent-audit.json"
CONTROLS = [BASE / f"actual-image-selector-grade14-h6-n5-native-positive-control-row{i}.json" for i in (2, 3, 4)]
OUT = BASE / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-independent-audit.json"
COUNTS = [9560, 18681, 18681, 35808, 103949]
ROWS = [(54817, 26898), (5864, 27070), (27031, 5739)]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix: list[list[int]]) -> int:
    if not matrix:
        return 0
    a = [[Fraction(x) for x in row] for row in matrix]
    m, n = len(a), len(a[0])
    lead = 0
    for col in range(n):
        pivot = next((i for i in range(lead, m) if a[i][col]), None)
        if pivot is None:
            continue
        a[lead], a[pivot] = a[pivot], a[lead]
        scale = a[lead][col]
        a[lead] = [x / scale for x in a[lead]]
        for i in range(m):
            if i != lead and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[lead])]
        lead += 1
        if lead == m:
            break
    return lead


def determinant(matrix: list[list[int]]) -> int:
    a = [[Fraction(x) for x in row] for row in matrix]
    n = len(a)
    result = Fraction(1)
    for col in range(n):
        pivot = next((i for i in range(col, n) if a[i][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            result = -result
        value = a[col][col]
        result *= value
        for i in range(col + 1, n):
            factor = a[i][col] / value
            for j in range(col + 1, n):
                a[i][j] -= factor * a[col][j]
    assert result.denominator == 1
    return result.numerator


def main() -> None:
    p = json.loads(PRIMARY.read_text())
    t = json.loads(TARGET.read_text())
    f = json.loads(FULL.read_text())
    before = json.loads(PREV.read_text())
    assert p["passed"] and t["passed"] and before["passed"]
    assert [(row["input"], row["output"]) for row in t["selected_rows"]] == ROWS
    assert json.loads(WEDGE.read_text())["passed"]
    for i, path in enumerate(N5):
        receipt = json.loads(path.read_text())
        entries = [x for x in receipt["entries"] if "sector" in x]
        assert receipt["passed"] and [x["target_weight_columns_scanned_until_first_hit"] for x in entries] == COUNTS
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in entries)
        control = json.loads(CONTROLS[i].read_text())
        assert control["unit_input_output"] == list(ROWS[i]) and any(int(x) for x in control["exact_row"])
    for i, path in enumerate(AUDITS, start=1):
        receipt = json.loads(path.read_text())
        assert receipt["passed"]
        assert [x["raw_target_weight_columns"] for x in receipt["entries"]] == COUNTS
        assert receipt["input_sha256"][str(N5[i].relative_to(ROOT))] == sha(N5[i])
    names = f["ordered_columns"]
    indices = [names.index(label) for label in t["source_columns"]]
    assert indices == [1, 9, 10, 3, 5, 7]
    q2 = [[row["values"][j] for j in range(3)] for row in t["selected_rows"]]
    q2_det = determinant(q2)
    assert q2_det == t["q2_three_by_three_determinant"] == p["q2_target_minor"]
    results = {}
    for branch in ("plus", "minus"):
        basis = before["branches"][branch]["remaining_source_basis"]
        remain = p["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 8 and rank(basis) == 8
        assert len(remain) == 5 and rank(remain) == 5
        selected = [[sum(row["values"][j] * b[indices[j]] for j in range(6)) for b in basis]
                    for row in t["selected_rows"]]
        assert rank(selected) == 3
        assert all(all(sum(row["values"][j] * b[indices[j]] for j in range(6)) == 0
                       for row in t["selected_rows"]) for b in remain)
        assert rank(basis + remain) == 8
        assert p["branches"][branch]["necessary_remaining_dimension"] == 5
        results[branch] = {"previous_dimension": 8, "selected_row_rank": 3,
                           "remaining_dimension": 5}
    paths = [PRIMARY, TARGET, FULL, PREV, *N5, *AUDITS, WEDGE, *CONTROLS]
    report = {
        "schema": "p06-grade14-h6-three-row-necessary-independent-audit-v1",
        "passed": True,
        "full_independent_n5_rows": {"third": sha(AUDITS[0]), "fourth": sha(AUDITS[1])},
        "n5_raw_weight_columns_per_row": sum(COUNTS),
        "q2_three_by_three_determinant": q2_det,
        "branches": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent exact dimension and dependency audit for the three common-parameter h6 necessary rows. Two newly independent full N5 raw-weight replays cover rows three and four; row two has the prior full scan. This supports only the bounded eight-to-five source reduction, not complete h6, later heights, or off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
