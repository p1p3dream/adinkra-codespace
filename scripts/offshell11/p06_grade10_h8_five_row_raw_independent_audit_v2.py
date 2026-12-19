#!/usr/bin/env python3
"""Exact five-row raw h8 rank from separately regenerated primitive and dressed rows."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_h8_three_row_independent_binder_v1 import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json"


def determinant(a):
    work = [[Fraction(x) for x in row] for row in a]
    n = len(work)
    result = Fraction(1)
    for i in range(n):
        pivot = next((j for j in range(i, n) if work[j][i]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != i:
            work[i], work[pivot] = work[pivot], work[i]
            result = -result
        value = work[i][i]
        result *= value
        for j in range(i + 1, n):
            scale = work[j][i] / value
            for k in range(i, n):
                work[j][k] -= scale * work[i][k]
    return result


def main():
    bindings = {}

    def get(name):
        path = P06 / name
        bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        d = json.loads(path.read_text())
        assert d.get("passed") is True
        return d

    producer = get("actual-image-curvature-fourform-grade10-h8-five-full-target-preflight-v2.json")
    q2_v2 = get("actual-image-curvature-fourform-grade10-h8-q2-two-additional-row-dual-target-v2.json")
    q2_independent = get("actual-image-curvature-fourform-grade10-h8-q2-two-extra-dual-independent-audit-v2.json")
    earlier = get("actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json")
    dressed = get("actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json")
    h6 = get("actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json")
    assert q2_v2["rows"][0]["source_values"] == q2_independent["rows"][0]["source_values"]
    assert q2_v2["rows"][1]["source_values"] == q2_independent["rows"][1]["source_values"]
    assert producer["selected_rows"] == earlier["selected_rows"] + [[5864, 10390], [5864, 27070]]
    assert producer["nine_source_indices"] == [1, 2, 3, 16, 17, 18, 30, 35, 37]
    source_names = ("q2-theta14-00010-copy1", "q2-theta14-00010-copy2", "q2-theta14-10100")
    last_two = [
        [row["source_values"][name] for name in source_names] + dressed["dressed_five_by_six_matrix"][offset]
        for row, offset in zip(q2_independent["rows"], (1, 2))
    ]
    rows = earlier["full_three_by_nine_target_matrix"] + last_two
    assert rows == producer["nine_source_raw_target_matrix"]
    assert rank(rows) == 5
    minor = determinant([row[:5] for row in rows])
    assert minor == -2170316864229007133196986535829831680000000000
    branch_results = {}
    for side in ("plus", "minus"):
        parent = [[Fraction(x) for x in row] for row in h6["branches"][side]["remaining_source_basis"]]
        saved = [[Fraction(x) for x in row] for row in producer["branches"][side]["raw_target_kernel_basis"]]
        assert len(parent) == 22 and len(saved) == 17
        assert rank(parent) == 22 and rank(saved) == 17
        assert rank(parent + saved) == 22
        projected = [[v[i] for i in producer["nine_source_indices"]] for v in parent]
        responses = [[sum(x * y for x, y in zip(row, coord)) for coord in projected] for row in rows]
        assert rank(projected) == 9 and rank(responses) == 5
        assert all(sum(x * v[i] for x, i in zip(row, producer["nine_source_indices"])) == 0 for row in rows for v in saved)
        branch_results[side] = {"post_h6_dimension": 22, "full_nine_coordinate_projection_rank": 9, "raw_five_row_rank": 5, "raw_kernel_dimension_before_correction": 17, "saved_raw_kernel_span_exact": True}
    report = {
        "schema": "p06-grade10-h8-five-row-raw-independent-audit-v2",
        "passed": True,
        "scope": "Five literal raw h8 target rows over all nine first-h8 source coordinates, using separately regenerated q2 primitive targets and dressed six-source targets. Exact rank5 on post-h6 22D and saved 17D raw kernel span verified in both branches. The fourth and fifth rows lack complete ambient h7 correction audits, so this is not a five-row selector reduction.",
        "selected_rows": producer["selected_rows"],
        "full_five_by_nine_raw_target_matrix": rows,
        "first_five_column_minor": str(minor),
        "branches": branch_results,
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
