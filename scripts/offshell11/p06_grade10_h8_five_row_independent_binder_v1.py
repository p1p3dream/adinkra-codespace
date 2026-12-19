#!/usr/bin/env python3
"""Independent exact five-row h8 correction and source-kernel binding."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from p06_grade10_h10_source_guided_independent_audit_v1 import kernel, rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAME = "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows, width):
    return len(rref(rows, width)[1])


def check_correction(path, row, degree, expected):
    x = json.loads(path.read_text())
    assert x["passed"]
    if degree == 1:
        assert x["total_raw_target_weight_columns_per_row"] == expected
        assert len(x["rows"]) == 1 and x["rows"][0]["input"] == row[0]
        assert x["rows"][0]["output"] == row[1]
        assert sum(x["rows"][0]["raw_weight_counts"]) == expected
        assert x["rows"][0]["positive_control"] != ["0", "0"]
    else:
        entries = x["entries"]
        assert len(entries) == 5
        assert all(entry["unit_input_output"] == list(row) and entry["all_rows_zero"] for entry in entries)
        assert sum(entry["raw_target_weight_columns"] for entry in entries) == expected


def main():
    ppath = BASE / NAME
    producer = json.loads(ppath.read_text())
    assert producer["passed"] and producer["selected_rows"] == [
        [54817, 26898], [27031, 5739], [2452, 1641], [5864, 10390], [5864, 27070]]
    bindings = producer["input_sha256"]
    assert all(sha(ROOT / path) == digest for path, digest in bindings.items())
    h6 = json.loads((BASE / "actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json").read_text())
    raw = json.loads((BASE / "actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json").read_text())
    three = json.loads((BASE / "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json").read_text())
    assert h6["passed"] and raw["passed"] and three["passed"]
    target = [[Q(z) for z in row] for row in raw["full_five_by_nine_raw_target_matrix"]]
    assert len(target) == 5 and all(len(row) == 9 for row in target)
    assert target[:3] == [[Q(z) for z in row] for row in three["full_three_by_nine_target_matrix"]]
    assert rank(target, 9) == 5
    assert producer["h8_nine_source_indices"] == [1, 2, 3, 16, 17, 18, 30, 35, 37]
    # Every ambient h7 term vanishes on both new literal rows on the full raw
    # target-weight basis, not merely on highest representatives.
    correction = {
        (5864, 10390): {
            1: "actual-image-curvature-fourform-grade10-h8-n1-row5864-10390-independent-audit-v1.json",
            3: "actual-image-curvature-fourform-grade10-h8-n3-row5864-10390-independent-audit-v1.json",
            5: "actual-image-curvature-fourform-grade10-h8-n5-row5864-10390-independent-audit-v1.json",
            7: "actual-image-curvature-fourform-grade10-h8-n7-first-independent-audit-v1.json",
        },
        (5864, 27070): {
            1: "actual-image-curvature-fourform-grade10-h8-n1-row5864-27070-independent-audit-v1.json",
            3: "actual-image-selector-grade18-h4-n3-second-row-independent-audit.json",
            5: "actual-image-selector-grade14-h6-n5-third-independent-audit.json",
            7: "actual-image-curvature-fourform-grade10-h8-n7-second-independent-audit-v1.json",
        },
    }
    counts = {1: 636, 3: 24484, 5: 186679, 7: 477743}
    for row, docs in correction.items():
        for degree, name in docs.items():
            check_correction(BASE / name, row, degree, counts[degree])
    controls = json.loads((BASE / "actual-image-curvature-fourform-grade10-h8-new-row-unrestricted-controls-independent-v1.json").read_text())
    assert controls["passed"]
    result = {}
    source_indices = producer["h8_nine_source_indices"]
    for sign in ("plus", "minus"):
        basis = [[Q(z) for z in v] for v in h6["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 22 and rank(basis, 38) == 22
        projected = [[v[i] for i in source_indices] for v in basis]
        response = [[sum(x * y for x, y in zip(row, col)) for col in projected] for row in target]
        assert rank(response, 22) == 5
        coeffs = kernel(response, 22)
        assert len(coeffs) == 17
        survivor = [[sum(c[j] * basis[j][i] for j in range(22)) for i in range(38)] for c in coeffs]
        assert rank(survivor, 38) == 17
        saved = [[Q(z) for z in v] for v in producer["branches"][sign]["remaining_source_basis"]]
        assert len(saved) == 17 and rank(saved, 38) == 17
        assert rank(saved + survivor, 38) == 17
        assert all(sum(a * v[i] for a, i in zip(row, source_indices)) == 0
                   for v in saved for row in target)
        result[sign] = {"source_dimension_before": 22, "selected_target_rank": 5,
                        "source_dimension_after": 17, "saved_kernel_span_exact": True}
    report = {"schema": "p06-grade10-h8-five-row-independent-binder-v1", "passed": True,
              "branches": result, "selected_rows": producer["selected_rows"],
              "ambient_h7_correction": "N7+sN5+s^2N3+s^3N1",
              "raw_columns_per_new_row": {str(k): v for k, v in counts.items()},
              "bindings": {str(ppath.relative_to(ROOT)): sha(ppath), **bindings},
              "scope": "Independent exact five-row matrix and saved 17D source-kernel replay on the correction-clean post-h6 22D plane. Both new rows have complete independent raw N7/N5/N3/N1 zero screens and unrestricted controls; prior three rows retain their independent correction binder. Necessary 22-to-17 reduction only, not full selector closure."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
