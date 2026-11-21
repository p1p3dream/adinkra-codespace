#!/usr/bin/env python3
"""Independent exact binding of the h10/h12 selected necessary rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIOR = BASE / "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json"
H10 = BASE / "actual-image-curvature-fourform-grade10-h10-full17-row1-3-independent-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
CONTROLS = BASE / "actual-image-curvature-fourform-grade10-h10-h9-row1-3-unrestricted-controls-independent-v1.json"
CORRECTIONS = tuple(BASE / f"actual-image-curvature-fourform-grade10-h10-h9-n{n}-row1-3-independent-audit-v1.json"
                    for n in (1, 3, 5, 7, 9))
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    matrix = [[Fraction(value) for value in row] for row in rows]
    if not matrix:
        return 0
    pivot = 0
    for col in range(len(matrix[0])):
        hit = next((r for r in range(pivot, len(matrix)) if matrix[r][col]), None)
        if hit is None:
            continue
        matrix[pivot], matrix[hit] = matrix[hit], matrix[pivot]
        factor = matrix[pivot][col]
        matrix[pivot] = [x / factor for x in matrix[pivot]]
        for r in range(pivot + 1, len(matrix)):
            factor = matrix[r][col]
            if factor:
                matrix[r] = [x - factor * y for x, y in zip(matrix[r], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def source_row(rows):
    result = [0] * 38
    for item in rows:
        index = item.get("source_index", item.get("index"))
        value = item.get("raw_row_value", item.get("raw_target_value"))
        assert result[index] == 0
        result[index] = value
    return result


def main():
    assert not OUT.exists()
    paths = (PRIOR, H12, H10, SOURCE, PRODUCER, CONTROLS, *CORRECTIONS)
    prior, h12, h10, source, producer, controls, *corrections = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (prior, h12, h10, source, producer, controls, *corrections))
    h12_row = source_row(h12["source_rows"])
    h10_row = source_row(h10["source_rows"])
    assert len([x for x in h12_row if x]) > 0
    assert len([x for x in h10_row if x]) > 0
    counts = (636, 24484, 186679, 477743, 477743)
    for n, correction, count in zip((1, 3, 5, 7, 9), corrections, counts):
        if n == 1:
            assert correction["total_raw_target_weight_columns_per_row"] == count
        else:
            assert sum(item["raw_target_weight_columns"] for item in correction["entries"]) == count
            assert all(item["all_rows_zero"] for item in correction["entries"])
    assert [len(item["radical_word"]) for item in controls["controls"]] == [3, 5, 7, 9]
    assert all(Fraction(item["exact_unrestricted_row"][0]) != 0 for item in controls["controls"])
    branches = {}
    for branch in ("plus", "minus"):
        basis15 = [[Fraction(x) for x in vector]
                   for vector in prior["branches"][branch]["remaining_source_basis"]]
        assert len(basis15) == 15 and rank(basis15) == 15
        projected_h10 = [sum(vector[i] * h10_row[i] for i in range(38)) for vector in basis15]
        projected_h12 = [sum(vector[i] * h12_row[i] for i in range(38)) for vector in basis15]
        assert rank([projected_h10, projected_h12]) == 2
        remaining = [[Fraction(x) for x in vector]
                     for vector in producer["branches"][branch]["remaining_source_basis"]]
        assert len(remaining) == 13 and rank(remaining) == 13
        assert all(sum(vector[i] * h10_row[i] for i in range(38)) == 0 and
                   sum(vector[i] * h12_row[i] for i in range(38)) == 0 for vector in remaining)
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in remaining]
                 for witness in source["branches"][branch]["image_witnesses"]]
        assert rank(image) == 3
        assert [str(x) for x in projected_h10] == producer["branches"][branch]["projected_h10_row_on_15d"]
        assert [str(x) for x in projected_h12] == producer["branches"][branch]["projected_h12_row_on_15d"]
        branches[branch] = {"joint_selected_row_rank": 2,
                            "joint_selected_source_dimension": 13,
                            "nonnull_fhat_image_rank_on_joint_kernel": 3}
    report = {"schema": "p06-grade10-h10-row1-3-h12-joint-selected-independent-v1",
              "passed": True, "branches": branches,
              "complete_h9_ambient_raw_weight_counts": list(counts),
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Exact independent assembly from audited h10 full17 and h12 full21 target rows, complete independent ambient h9 N1/N3/N5/N7/N9 raw-weight zeros and unrestricted controls. Their selected rows have rank two on the prior 15D family, giving a necessary 13D kernel with normalized-nonnull image rank three. No full selector or grade-ten no-go claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
