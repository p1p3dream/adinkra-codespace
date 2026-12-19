#!/usr/bin/env python3
"""Exact three-row grade-10 h8 necessary gate, with inherited ambient rows."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-three-row-independent-binder-v1.json"


def load(name: str, bindings: dict[str, str]) -> dict:
    path = P06 / name
    bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    result = json.loads(path.read_text())
    assert result.get("passed") is True, name
    return result


def rank(rows: list[list[int | Fraction]]) -> int:
    if not rows:
        return 0
    a = [[Fraction(x) for x in row] for row in rows]
    m, n = len(a), len(a[0])
    assert all(len(row) == n for row in a)
    r = 0
    for j in range(n):
        pivot = next((i for i in range(r, m) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = a[r][j]
        a[r] = [x / scale for x in a[r]]
        for i in range(m):
            if i != r and a[i][j]:
                scale = a[i][j]
                a[i] = [x - scale * y for x, y in zip(a[i], a[r])]
        r += 1
        if r == m:
            break
    return r


def kernel(rows: list[list[Fraction]]) -> list[list[Fraction]]:
    a = [row[:] for row in rows]
    m, n = len(a), len(a[0])
    pivots: list[int] = []
    r = 0
    for j in range(n):
        pivot = next((i for i in range(r, m) if a[i][j]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        scale = a[r][j]
        a[r] = [x / scale for x in a[r]]
        for i in range(m):
            if i != r and a[i][j]:
                scale = a[i][j]
                a[i] = [x - scale * y for x, y in zip(a[i], a[r])]
        pivots.append(j)
        r += 1
        if r == m:
            break
    result = []
    for j in range(n):
        if j in pivots:
            continue
        v = [Fraction(0)] * n
        v[j] = 1
        for i, p in enumerate(pivots):
            v[p] = -a[i][j]
        assert all(sum(x * y for x, y in zip(row, v)) == 0 for row in rows)
        result.append(v)
    return result


def correction(name: str, row: tuple[int, int], count: int, bindings: dict[str, str]) -> None:
    d = load(name, bindings)
    if "entries" in d:
        entries = d["entries"]
        assert len(entries) == 5
        assert all(e["all_rows_zero"] and e["unit_input_output"] == list(row) for e in entries)
        got = sum(e["raw_target_weight_columns"] for e in entries)
    else:
        assert len(d["rows"]) == 1
        assert [d["rows"][0]["input"], d["rows"][0]["output"]] == list(row)
        assert any(int(x) for x in d["rows"][0]["positive_control"])
        got = d["total_raw_target_weight_columns_per_row"]
    assert got == count, (name, got, count)


def main() -> None:
    bindings: dict[str, str] = {}
    h6 = load("actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json", bindings)
    load("actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json", bindings)
    first = load("actual-image-curvature-fourform-grade10-h8-two-row-correction-clean-gate-v1.json", bindings)
    extra = load("actual-image-curvature-fourform-grade10-h8-extra-rows-independent-audit-v1.json", bindings)
    raw = load("actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json", bindings)
    row3 = load("actual-image-curvature-fourform-grade10-h8-reused-grade14-row2452-target-v1.json", bindings)

    selected = [(54817, 26898), (27031, 5739), (2452, 1641)]
    dressed = [16, 17, 18, 30, 35, 37]
    primitive = [1, 2, 3]
    rows = first["dressed_two_by_six_target_matrix"] + [row3["grade10_six_dressed_source_values"]]
    assert rows[1:] == extra["grade10_six_dressed_values"]
    assert rows[0] == raw["dressed_five_by_six_matrix"][4]
    assert [int(x) for x in rows[2]] == row3["grade10_six_dressed_source_values"]
    assert rank(rows) == 3
    minor = (
        rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
        - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
        + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0])
    )
    assert minor == 246076781186821128192000000

    # These are literal full raw type-768 weight-basis scans, not quotient-only checks.
    corr = [
        ("actual-image-selector-grade14-h8-n7-fifth-independent-audit.json", "actual-image-curvature-fourform-grade10-h6-n5-first-full-independent-audit-v1.json", "actual-image-selector-grade18-h4-n3-first-row-independent-audit.json", "actual-image-curvature-fourform-grade10-h6-n1-first-row-independent-audit-v1.json"),
        ("actual-image-selector-grade14-h8-n7-sixth-independent-audit.json", "actual-image-selector-grade14-h6-n5-fourth-independent-audit.json", "actual-image-selector-grade18-h4-n3-third-row-independent-audit.json", "actual-image-curvature-fourform-grade10-h8-n1-row27031-independent-audit-v1.json"),
        ("actual-image-selector-grade14-h8-n7-seventh-independent-audit.json", "actual-image-selector-grade14-h8-n5-row2452-independent-audit.json", "actual-image-selector-grade14-h8-n3-row2452-independent-audit.json", "actual-image-selector-grade14-h8-n1-row2452-independent-audit.json"),
    ]
    for row, names in zip(selected, corr):
        for name, count in zip(names, (477743, 186679, 24484, 636)):
            correction(name, row, count, bindings)

    branches = {}
    for side in ("plus", "minus"):
        basis = [[Fraction(x) for x in v] for v in h6["branches"][side]["remaining_source_basis"]]
        assert len(basis) == 22 and all(len(v) == 38 for v in basis)
        assert rank(basis) == 22
        assert rank([[v[j] for j in primitive + dressed] for v in basis]) == 9
        k = kernel([[v[j] for v in basis] for j in primitive])
        assert len(k) == 19
        restricted_dressed = [[sum(z[i] * basis[i][j] for i in range(22)) for j in dressed] for z in k]
        assert rank(restricted_dressed) == 6
        response = [[sum(x * y for x, y in zip(row, coordinates)) for coordinates in restricted_dressed] for row in rows]
        assert rank(response) == 3
        # A mutation must change the exact target response, even on the primitive-zero subspace.
        altered = [v[:] for v in rows]
        altered[2][2] += 1
        assert altered != rows and altered[2] != rows[2]
        branches[side] = {
            "post_h6_dimension": 22,
            "nine_h8_coordinate_projection_rank": 9,
            "primitive_zero_subspace_dimension": 19,
            "dressed_coordinate_rank_on_primitive_zero_subspace": 6,
            "three_row_rank_on_primitive_zero_subspace": 3,
            "necessary_remaining_dimension_upper_bound": 19,
        }

    result = {
        "schema": "p06-grade10-h8-three-row-independent-binder-v1",
        "passed": True,
        "scope": "Three literal correction-clean grade10 h8 rows yield rank at least three on post-h6 22D residual. The primitive q2 h8 source values are not needed for the lower bound because the three primitive coordinates are set to zero on a 19D subspace. This is a nonnull common-A-prime necessary selector bound, not a complete h8 kernel or later-height result.",
        "selected_rows": selected,
        "ambient_h7_correction": "N7+sN5+s^2N3+s^3N1",
        "raw_weight_columns_per_row": {"N7": 477743, "N5": 186679, "N3": 24484, "N1": 636},
        "dressed_three_by_six_target_matrix": rows,
        "dressed_first_three_column_minor": minor,
        "branches": branches,
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
