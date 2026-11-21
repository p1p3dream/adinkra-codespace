#!/usr/bin/env python3
"""Exact h10 source-coordinate projection on certified g10 post-h8 19-planes."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = [
    BASE / "actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h10-all-block-inventory-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h8-five-full-target-preflight-v2.json",
    BASE / "actual-image-curvature-fourform-grade10-h8-five-row-raw-independent-audit-v2.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-active-coordinate-projection-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measure(basis, groups):
    rows = [[Fraction(x) for x in v] for v in basis]
    assert all(len(v) == 38 for v in rows)
    return {name: rank([[v[i] for i in group] for v in rows], len(group))
            for name, group in groups.items()}


def main():
    h8, h8_independent, inventory, raw5, raw5_independent = [
        json.loads(path.read_text()) for path in FILES
    ]
    assert all(item["passed"] for item in (h8, h8_independent, inventory, raw5, raw5_independent))
    groups = {
        "first_h2_four": [19, 20, 21, 31],
        "first_h6_seven": [4, 5, 6, 7, 22, 23, 32],
        "first_h10_six": [0, 8, 9, 24, 33, 36],
    }
    assert inventory["indices_by_first_height"] == {
        "2": groups["first_h2_four"],
        "6": groups["first_h6_seven"],
        "10": groups["first_h10_six"],
    }
    groups["all_h10_arithmetic_candidates"] = [
        block["source_index"] for block in inventory["source_blocks"]
    ]
    result = {}
    for branch in ("plus", "minus"):
        certified = h8["branches"][branch]["remaining_source_basis"]
        prospective = raw5["branches"][branch]["raw_target_kernel_basis"]
        assert len(certified) == 19 and len(prospective) == 17
        rank19 = measure(certified, groups)
        rank17 = measure(prospective, groups)
        assert rank19 == rank17 == {
            "first_h2_four": 0,
            "first_h6_seven": 4,
            "first_h10_six": 6,
            "all_h10_arithmetic_candidates": 10,
        }
        result[branch] = {
            "certified_post_h8_three_row_residual_dimension": 19,
            "certified_h10_candidate_coordinate_ranks": rank19,
            "raw_five_row_kernel_dimension_pending_correction": 17,
            "conditional_raw_five_row_h10_coordinate_ranks": rank17,
        }
    receipt = {
        "schema": "p06-grade10-h10-active-coordinate-projection-v1",
        "passed": True,
        "scope": "Exact source-coordinate projection only. On the certified post-h8 three-row C-kernel, h10 arithmetic candidate coefficients have rank10, with all first-h2 coefficients already zero. The raw five-row kernel has the same ranks but is not a selector residual until two new h7 ambient correction rows are independently sealed. No h10 source-jet, target or selector claim.",
        "groups": groups,
        "branches": result,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in FILES},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
