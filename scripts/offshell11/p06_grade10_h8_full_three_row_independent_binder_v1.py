#!/usr/bin/env python3
"""Exact full nine-source h8 selected-row rank and residual-span replay."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_h8_three_row_independent_binder_v1 import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json"


def main():
    bindings = {}

    def get(name):
        path = P06 / name
        bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        result = json.loads(path.read_text())
        assert result.get("passed") is True
        return result

    producer = get("actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json")
    lower = get("actual-image-curvature-fourform-grade10-h8-three-row-independent-binder-v1.json")
    primitive = get("actual-image-curvature-fourform-grade10-h8-q2-dual-independent-audit-v1.json")
    dressed = get("actual-image-curvature-fourform-grade10-h8-extra-rows-independent-audit-v1.json")
    first = get("actual-image-curvature-fourform-grade10-h8-dressed-raw-independent-audit-v1.json")
    h6 = get("actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json")
    assert producer["selected_rows"] == lower["selected_rows"]
    assert producer["nine_h8_source_indices"] == [1, 2, 3, 16, 17, 18, 30, 35, 37]
    names = ["q2-theta14-00010-copy1", "q2-theta14-00010-copy2", "q2-theta14-10100"]
    dressed_rows = [first["dressed_five_by_six_matrix"][4]] + dressed["grade10_six_dressed_values"]
    rows = []
    for i, item in enumerate(primitive["rows"]):
        assert [item["input"], item["output"]] == producer["selected_rows"][i]
        rows.append([item["source_values"][name] for name in names] + dressed_rows[i])
    assert rows == producer["nine_source_three_row_raw_target_matrix"]
    assert rows == [a[:3] + b for a, b in zip(rows, lower["dressed_three_by_six_target_matrix"])]
    assert rank(rows) == 3

    branch_results = {}
    cols = producer["nine_h8_source_indices"]
    for side in ("plus", "minus"):
        parent = [[Fraction(x) for x in row] for row in h6["branches"][side]["remaining_source_basis"]]
        saved = [[Fraction(x) for x in row] for row in producer["branches"][side]["remaining_source_basis"]]
        assert len(parent) == 22 and len(saved) == 19
        assert all(len(v) == 38 for v in parent + saved)
        assert rank(parent) == 22 and rank(saved) == 19
        assert rank(parent + saved) == 22
        projected = [[v[j] for j in cols] for v in parent]
        response = [[sum(x * y for x, y in zip(row, coord)) for coord in projected] for row in rows]
        assert rank(projected) == 9 and rank(response) == 3
        for vector in saved:
            assert all(sum(x * vector[j] for x, j in zip(row, cols)) == 0 for row in rows)
        assert 22 - rank(response) == 19
        branch_results[side] = {
            "post_h6_dimension": 22,
            "nine_source_coordinate_projection_rank": 9,
            "full_selected_target_rank": 3,
            "remaining_dimension": 19,
            "producer_residual_basis_rank": 19,
            "producer_residual_span_equals_recomputed_kernel": True,
        }

    report = {
        "schema": "p06-grade10-h8-full-three-row-independent-binder-v1",
        "passed": True,
        "scope": "All nine first-h8 source coordinates with independently regenerated primitive q2 target rows and independently replayed six dressed target rows. Three complete inherited ambient h7 correction rows are separately bound. Exact selected necessary 22-to-19 reduction on both nonnull common-A-prime branches; later heights and full selector remain open.",
        "selected_rows": producer["selected_rows"],
        "full_three_by_nine_target_matrix": rows,
        "branches": branch_results,
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
