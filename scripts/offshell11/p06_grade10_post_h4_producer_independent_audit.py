#!/usr/bin/env python3
"""Bind the producer's post-h4 basis to the independently replayed C intersection."""

import hashlib
import json
from pathlib import Path

from p06_grade10_post_h4_c_intersection_independent_audit import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
INDEPENDENT = P06 / "actual-image-curvature-fourform-grade10-post-h4-c-intersection-independent-audit-v1.json"
STREAM = P06 / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-post-h4-producer-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary, independent, stream = [json.loads(path.read_text())
                                     for path in (PRIMARY, INDEPENDENT, STREAM)]
    assert primary["passed"] and independent["passed"] and stream["passed"]
    assert primary["gate_coordinate_indices"] == (
        independent["constraint_supports"]["h0"] +
        independent["constraint_supports"]["h2"])
    assert len(primary["h4_selected_rows"]) == 5
    checks = {}
    for branch in ("plus", "minus"):
        saved = primary["branches"][branch]
        c_kernel = stream["branches"][branch]["C_integer_kernel_basis"]
        post = [[int(x) if "/" not in x else __import__("fractions").Fraction(x)
                 for x in row] for row in saved["post_h4_basis"]]
        assert len(post) == 25 and all(len(row) == 38 for row in post)
        assert rank(post) == 25
        assert rank(c_kernel + post) == 35
        indices = saved["h6_seven_coordinate_indices"]
        assert indices == [4, 5, 6, 7, 22, 23, 32]
        assert rank([[row[i] for i in indices] for row in post]) == 7
        assert saved["h6_seven_coordinate_projection_rank"] == 7
        assert independent["branches"][branch]["post_h4_constrained_dimension"] == 25
        checks[branch] = {
            "post_h4_basis_rank": 25,
            "contained_in_complete_C_kernel": True,
            "h6_seven_coordinate_projection_rank": 7,
        }
    out = {
        "schema": "p06-grade10-post-h4-producer-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, INDEPENDENT, STREAM)},
        "branches": checks,
        "scope": "Producer post-h4 basis independently verified as rank25, contained in complete38 exact C kernel and dimension-matched to independent first-height intersection. H6 seven-coordinate projection rank7. No h6 target or correction claim.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
