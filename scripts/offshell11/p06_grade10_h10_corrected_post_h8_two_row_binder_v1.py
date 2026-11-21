#!/usr/bin/env python3
"""Reproject two correction-clean h10 rows onto corrected h6+h8 16-plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q1-pair-dual-v1.json",
    "actual-image-curvature-fourform-grade10-h10-q3-four-source-dual-v1.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    h8, h8_ind, old, old_ind, q1, q3, ambient = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (h8, h8_ind, old, old_ind, q1, q3, ambient))
    assert h8_ind["producer_sha256"] == sha(paths[0])
    assert old_ind["bindings"][str(paths[2].relative_to(ROOT))] == sha(paths[2])
    rows = old["selected_rows"]
    assert [(entry["input"], entry["output"]) for entry in rows] == [(2452, 1641), (27031, 5739)]
    assert [(entry["input"], entry["output"]) for entry in q1["rows"]] == [(2452, 1641), (27031, 5739)]
    assert [(entry["input"], entry["output"]) for entry in q3["rows"]] == [(2452, 1641), (27031, 5739)]
    assert "two exterior dual transforms" in q3["scope"]
    assert "two-stage d16 q3" in q1["scope"]
    targets = [entry["full38_target_row"] for entry in rows]
    assert all(len(row) == 38 for row in targets)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in row] for row in h8["branches"][sign]["corrected_full38_source_basis"]]
        assert len(basis) == rank(basis, 38) == 16
        projected = [[sum(target[i] * vector[i] for i in range(38)) for vector in basis]
                     for target in targets]
        assert rank(projected, 16) == 2
        kernel = nullspace(projected, 16)
        residual = [[sum(coeff[j] * basis[j][i] for j in range(16)) for i in range(38)]
                    for coeff in kernel]
        assert len(residual) == rank(residual, 38) == 14
        assert all(sum(target[i] * vector[i] for i in range(38)) == 0
                   for target in targets for vector in residual)
        branches[sign] = {
            "corrected_post_h8_dimension": 16,
            "two_row_rank": 2,
            "necessary_remaining_dimension": 14,
            "corrected_full38_source_basis": [[str(x) for x in vector] for vector in residual],
        }
    result = {
        "schema": "p06-grade10-h10-corrected-post-h8-two-row-binder-v1",
        "passed": True,
        "scope": "Two independently sourced and same-row h9-correction-clean literal h10 rows on the corrected 16D necessary source plane have rank2 in both signs, leaving a new exact 14D necessary plane. The old selected15 basis is not reused. Later heights and full selector remain open.",
        "selected_rows": [[entry["input"], entry["output"]] for entry in rows],
        "full38_target_rows": targets,
        "source_path_audit": {"q3_primitive": "two exterior dual transforms",
                              "q1_primitive": "pair contractor calibrated against independent two-stage q3",
                              "dressed": "grade14 inherited literal target rows"},
        "ambient_h9_correction": "inherited independently audited same literal grade14 h10 rows",
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
