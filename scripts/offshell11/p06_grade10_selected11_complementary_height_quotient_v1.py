#!/usr/bin/env python3
"""Choose image-bearing sources invisible to one of h12 and h14."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-complementary-height-quotient-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    image_receipt, binder = [json.loads(path.read_text()) for path in (IMAGE, BINDER)]
    assert image_receipt["passed"] and binder["passed"]
    index = {h: image_receipt[f"h{h}_source_indices"] for h in (12, 14)}
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector] for vector in
                 binder["branches"][sign]["remaining_full38_source_basis"]]
        image = [[Fraction(x) for x in row] for row in
                 image_receipt["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(basis, 38) == 11 and rank(image, 11) == 3
        coordinate = {h: [[vector[i] for vector in basis] for i in index[h]] for h in (12, 14)}
        assert rank(coordinate[12] + coordinate[14], 11) == 11
        branch = {}
        for invisible in (12, 14):
            visible = 26 - invisible
            kernel = nullspace(coordinate[invisible], 11)
            image_on_kernel = [[sum(row[j] * vector[j] for j in range(11))
                                for vector in kernel] for row in image]
            image_rank = rank(image_on_kernel, len(kernel))
            options = []
            for j, vector in enumerate(kernel):
                full = [sum(vector[k] * basis[k][i] for k in range(11)) for i in range(38)]
                opposite_support = sum(full[i] != 0 for i in index[visible])
                options.append((opposite_support, j, full,
                                [row[j] for row in image_on_kernel]))
            chosen = []
            chosen_values = []
            for _, j, full, value in sorted(options):
                if rank(chosen_values + [value], 3) > len(chosen_values):
                    chosen.append((j, full, value))
                    chosen_values.append(value)
                    if len(chosen) == image_rank:
                        break
            assert len(chosen) == image_rank
            branch[f"h{invisible}_invisible"] = {
                "coordinate_rank": rank(coordinate[invisible], 11),
                "coordinate_kernel_dimension": len(kernel),
                "nonnull_fhat_rank_on_kernel": image_rank,
                "opposite_visible_height": visible,
                "image_representatives": [{
                    "kernel_basis_index": j,
                    "full38_source_nonzero": [[i, str(value)] for i, value in enumerate(full) if value],
                    "opposite_height_nonzero_source_indices": [i for i in index[visible] if full[i]],
                    "nonnull_fhat_witness_values": [str(x) for x in value],
                } for j, full, value in chosen],
            }
        branches[sign] = branch
    report = {
        "schema": "p06-grade10-selected11-complementary-height-quotient-v1",
        "passed": True,
        "branches": branches,
        "joint_h12_h14_formal_coordinate_rank": 11,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (IMAGE, BINDER)},
        "scope": "Exact source-coordinate planning on the selected11D homogeneous grade10 common-A' family. The listed image-bearing representatives are formally invisible at one height and must be probed through the opposite height. Formal coordinate coverage is not a physical target or ambient correction certificate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
