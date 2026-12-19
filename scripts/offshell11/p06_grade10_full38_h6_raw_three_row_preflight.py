#!/usr/bin/env python3
"""Exact raw h6 three-row projection on the post-h4 constrained source space."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = [
    BASE / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    BASE / "actual-image-curvature-fourform-grade10-h6-primitive-bounded-zero-rows.json",
    BASE / "actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json",
    BASE / "actual-image-curvature-fourform-grade14-h4-three-source-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-full38-h6-raw-three-row-preflight-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    intersect, manifest, zeros, prior, prior_ind = [json.loads(p.read_text()) for p in FILES]
    assert all(d["passed"] for d in (intersect, manifest, zeros, prior, prior_ind))
    names = [x["name"] for x in manifest["ordered_columns"]]
    assert names[22] == "q5-theta20-20100-s1-copy1"
    assert names[23] == "q5-theta20-20100-s1-copy2"
    assert names[32] == "q7-theta24-20100-s2-copy1"
    labels = [(r["input"], r["output"]) for r in prior["selected_rows"]]
    assert labels == [(54817, 26898), (6169, 5739), (46241, 27058)]
    zmap = {(r["input"], r["output"]): r for r in zeros["rows"]}
    assert all(zmap[key]["four_primitive_raw_values"] == [0, 0, 0, 0] for key in labels)
    row7 = [[0, 0, 0, 0] + r["values"] for r in prior["selected_rows"]]
    assert rank(row7, 7) == 3
    branches = {}
    h6indices = [4, 5, 6, 7, 22, 23, 32]
    for sign in ("plus", "minus"):
        basis = [[Fraction(s) for s in row] for row in intersect["branches"][sign]["post_h4_basis"]]
        assert len(basis) == 25
        projected = [
            [sum(row[k] * basis[j][h6indices[k]] for k in range(7)) for j in range(25)]
            for row in row7
        ]
        assert rank(projected, 25) == 3
        branches[sign] = {
            "post_h4_source_dimension": 25,
            "raw_h6_three_row_rank": 3,
            "raw_h6_three_row_projected_vectors": [[str(x) for x in v] for v in projected],
            "raw_h6_three_row_kernel_dimension": 22,
        }
    receipt = {
        "schema": "p06-grade10-full38-h6-raw-three-row-preflight-v1",
        "passed": True,
        "scope": "Raw Fhat target rank on the exact post-h4 nonnull constrained 25D source. Ambient h5=N5+sN3+s^2N1 correction not screened; no selector dimension drop.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in FILES},
        "selected_rows": [[a, b] for a, b in labels],
        "h6_seven_column_indices": h6indices,
        "raw_three_by_seven_matrix": row7,
        "branches": branches,
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
