#!/usr/bin/env python3
"""Independent exact raw target rank for two h14 literal rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIOR = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
FIRST = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json"
SECOND = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-independent-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-raw-rank-independent-v1.json"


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
        divisor = matrix[pivot][col]
        matrix[pivot] = [x / divisor for x in matrix[pivot]]
        for row in range(pivot + 1, len(matrix)):
            factor = matrix[row][col]
            if factor:
                matrix[row] = [x - factor * y for x, y in zip(matrix[row], matrix[pivot])]
        pivot += 1
        if pivot == len(matrix):
            break
    return pivot


def row(payload):
    result = [0] * 38
    for entry in payload["source_rows"]:
        result[entry["source_index"]] = entry["raw_row_value"]
    return result


def main():
    assert not OUT.exists()
    paths = (PRIOR, FIRST, SECOND, SOURCE)
    prior, first, second, source = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (prior, first, second, source))
    rows = (row(first), row(second))
    branches = {}
    for branch in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in prior["branches"][branch]["remaining_source_basis"]]
        assert len(basis) == 13 and rank(basis) == 13
        projected = [[sum(value[i] * vector[i] for i in range(38)) for vector in basis]
                     for value in rows]
        assert rank(projected) == 2
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in basis]
                 for witness in source["branches"][branch]["image_witnesses"]]
        assert rank(image) == 3 and rank(image + projected) == 5
        branches[branch] = {"prior_selected_source_dimension": 13,
                            "two_raw_h14_row_rank": 2,
                            "raw_two_row_kernel_dimension": 11,
                            "nonnull_fhat_image_rank_on_raw_kernel": 3,
                            "projected_rows": [[str(x) for x in vector] for vector in projected]}
    result = {"schema": "p06-grade10-h14-two-row-raw-rank-independent-v1",
              "passed": True, "branches": branches,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Two independently replayed full17 h14 literal target rows have exact rank two on the prior selected13D source family. The normalized-nonnull image remains rank three on their raw joint kernel. Ambient h13 correction rows are not bound, so 13-to11 is not yet a necessary selector gate."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
