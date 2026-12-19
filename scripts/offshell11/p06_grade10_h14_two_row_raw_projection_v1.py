#!/usr/bin/env python3
"""Project two full-PBW h14 rows onto the selected grade10 source plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
ROW1 = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-dual-v1.json"
ROW2 = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-dual-v1.json"
SELECTED = BASE / "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-raw-projection-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    files = (ROW1, ROW2, SELECTED, SOURCE)
    row1, row2, selected, source = [json.loads(path.read_text()) for path in files]
    assert all(item["passed"] for item in (row1, row2, selected, source))
    rows = [row1["full38_raw_target_row"], row2["full38_raw_target_row"]]
    assert all(len(row) == 38 for row in rows)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in selected["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 13 and rank(basis, 38) == 13
        projected = [[sum(Fraction(row[i]) * vector[i] for i in range(38))
                      for vector in basis] for row in rows]
        assert rank(projected, 13) == 2
        kernel = nullspace(projected, 13)
        assert len(kernel) == 11
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in basis]
                 for witness in source["branches"][sign]["image_witnesses"]]
        image_on_kernel = [[sum(row[j] * vector[j] for j in range(13))
                            for vector in kernel] for row in image]
        assert rank(image_on_kernel, 11) == 3
        branches[sign] = {
            "projected_raw_rows": [[str(value) for value in row] for row in projected],
            "raw_row_rank_on_selected13": 2,
            "raw_kernel_dimension": 11,
            "nonnull_fhat_rank_on_raw_kernel": 3,
            "raw_kernel_basis_coordinates": [[str(value) for value in vector] for vector in kernel],
        }
    receipt = {
        "schema": "p06-grade10-h14-two-row-raw-projection-v1",
        "passed": True,
        "unit_input_output": [[2452, 1641], [27031, 5739]],
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
        "scope": "Exact raw h14 rank two on the previously certified selected 13D source plane in both sign branches. The resulting raw kernel has dimension 11 and normalized-nonnull image rank three. This is not a selector gate until complete h13 ambient correction annihilation is independently established on both literal rows.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
