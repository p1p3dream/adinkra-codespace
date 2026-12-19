#!/usr/bin/env python3
"""Exact image-rank bound on the full h12 active-coordinate kernel."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
SAMPLE = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-reachable-raw-rows-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-bound-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    cache, binder, source, sample = [json.loads(p.read_text()) for p in
                                      (CACHE, BINDER, SOURCE, SAMPLE)]
    assert all(x["passed"] for x in (cache, binder, source, sample))
    indices = [e["index"] for e in cache["entries"]]
    assert len(indices) == 21 and len(set(indices)) == 21
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v]
                 for v in binder["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 14 and rank(basis, 38) == 14
        coordinate = [[v[i] for v in basis] for i in indices]
        image = [[sum(Fraction(w["row"][i]) * v[i] for i in range(38)) for v in basis]
                 for w in source["branches"][sign]["image_witnesses"]]
        coordinate_rank = rank(coordinate, 14)
        image_rank = rank(image, 14)
        joint_rank = rank(coordinate + image, 14)
        kernel = nullspace(coordinate, 14)
        assert coordinate_rank == 9 and image_rank == 3 and len(kernel) == 5
        kernel_image = [[sum(row[j] * kernel[k][j] for j in range(14))
                         for k in range(5)] for row in image]
        image_rank_on_kernel = rank(kernel_image, 5)
        assert image_rank_on_kernel == joint_rank - coordinate_rank
        assert image_rank_on_kernel == (3 if sign == "plus" else 2)
        sampled = [[sum(Fraction(row["full38_raw_target_row"][i]) * v[i]
                        for i in range(38)) for v in basis] for row in sample["rows"]]
        assert rank(sampled, 14) == 6
        assert rank(sampled + image, 14) == 9
        assert rank(sampled + coordinate, 14) == coordinate_rank
        branches[sign] = {
            "selected_source_dimension": 14,
            "active_h12_coordinate_rank": coordinate_rank,
            "active_h12_coordinate_kernel_dimension": len(kernel),
            "nonnull_image_rank": image_rank,
            "coordinate_plus_image_joint_rank": joint_rank,
            "coordinate_image_rowspace_intersection_dimension": coordinate_rank + image_rank - joint_rank,
            "nonnull_image_rank_on_complete_h12_coordinate_kernel": image_rank_on_kernel,
            "sampled_six_raw_row_rank": rank(sampled, 14),
            "sampled_six_plus_image_joint_rank": rank(sampled + image, 14),
        }
    result = {
        "schema": "p06-grade10-h12-active-coordinate-image-bound-v1",
        "passed": True,
        "active_source_indices": indices,
        "branches": branches,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (CACHE, BINDER, SOURCE, SAMPLE)},
        "scope": "Exact source-coordinate bound on the selected post-h12-row0-to2 14D kernel. Every h12 raw target functional factors through these 21 coordinates, and complete ambient correction can only reduce its rowspace, so h12 alone cannot remove all normalized-nonnull image: rank3 persists on the full h12 coordinate kernel in plus, rank2 in minus. This is not an h12 target-rank or selector-survival certificate; other heights and earlier unselected rows remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
