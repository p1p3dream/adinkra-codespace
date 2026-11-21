#!/usr/bin/env python3
"""Exact inherited h10 dressed-column preflight on the certified g10 19-plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h8-h10-candidate-inventory-v1.json",
    "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    "actual-image-curvature-fourform-grade14-q1-theta16-00100-copies.json",
    "actual-image-curvature-fourform-grade14-h8-geometric-first-jets.json",
    "actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json",
    "actual-image-curvature-fourform-grade14-h8-geometric-selected-row-replay.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-obstruction.json",
    "actual-image-curvature-fourform-grade14-h10-two-row-necessary-independent-audit.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = [BASE / name for name in NAMES]
    b, independent, inventory, manifest, copies, geometric_jets, extra, geom, correction, correction_independent = [
        json.loads(path.read_text()) for path in paths
    ]
    assert all(x["passed"] for x in (b, independent, inventory, manifest, copies, geometric_jets, extra, geom, correction, correction_independent))
    assert copies["geometric_equals_factor_times_copy2"] == 8
    assert b["selected_rows"] == independent["selected_rows"]
    assert correction_independent["N9_raw_target_weight_columns_each_row"] == 477743
    assert correction_independent["primary_sha256"] == sha(paths[-2])
    source_indices = [8, 9, 24, 33, 36]
    ordered = manifest["ordered_columns"]
    first_h10 = {entry["source_index"]: entry for entry in inventory["h10"]}
    assert all(i in first_h10 and ordered[i]["first_height"] == 10 for i in source_indices)
    assert ordered[8]["payload_sha256"] == copies["entries"][0]["payload_sha256"]
    assert ordered[9]["payload_sha256"] == copies["entries"][1]["payload_sha256"]
    assert [ordered[i]["payload_sha256"] for i in (24, 33, 36)] == [
        entry["gpu_sha256"] for entry in geometric_jets["entries"]
    ]
    rows = [(2452, 1641), (27031, 5739)]
    assert [list(r) for r in rows] == [list(r) for r in correction["selected_rows"]]
    matrix = []
    for row in rows:
        g = next(x["four_geometric_values"] for x in geom["rows"] if (x["input"], x["output"]) == row)
        e = next(x["values"] for x in extra["rows"] if (x["input"], x["output"]) == row)
        assert e[0] == g[0]
        matrix.append([Fraction(e[1]), Fraction(g[0], 8), *map(Fraction, g[1:])])
    minor = matrix[0][0] * matrix[1][1] - matrix[0][1] * matrix[1][0]
    assert minor
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in row] for row in b["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 19 and all(len(v) == 38 for v in basis)
        coords = [[v[i] for i in source_indices] for v in basis]
        assert rank(coords, 5) == 5
        projected = [[sum(row[k] * coords[j][k] for k in range(5)) for j in range(19)] for row in matrix]
        assert rank(projected, 19) == 2
        projected_minor = projected[0][3] * projected[1][4] - projected[0][4] * projected[1][3]
        assert projected_minor == 1824396193447280640000000
        branches[sign] = {
            "residual_dimension": 19,
            "five_inherited_coordinate_projection_rank": 5,
            "dressed_only_two_row_response_rank": 2,
            "dressed_only_projected_basis_columns_3_4_minor": str(projected_minor),
        }
    receipt = {
        "schema": "p06-grade10-h10-inherited-two-row-preflight-v1",
        "passed": True,
        "scope": "Exact dressed-only raw h10 preflight on the independently certified post-h8 19-plane. The two literal rows have independently sealed grade14 h9 ambient correction zeros, but the g10 primitive q1 h10 target and all possible higher jets of earlier channels are not included. No full g10 h10 target rank or selector dimension drop is claimed.",
        "selected_rows": [list(row) for row in rows],
        "inherited_g10_source_indices": source_indices,
        "two_by_five_inherited_raw_target_matrix": [[str(x) for x in row] for row in matrix],
        "first_two_inherited_columns_minor": str(minor),
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
