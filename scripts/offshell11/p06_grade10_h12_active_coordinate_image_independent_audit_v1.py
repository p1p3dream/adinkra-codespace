#!/usr/bin/env python3
"""Exact h12 active-coordinate projection and nonnull-image rank audit."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-bound-v1.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Q(x) for x in row]
        for p, old in sorted(pivots.items()):
            if row[p]:
                a = row[p]
                row = [x - a * y for x, y in zip(row, old)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is not None:
            a = row[p]
            pivots[p] = [x / a for x in row]
    return len(pivots)


def dot(a, b):
    return sum(Q(x) * Q(y) for x, y in zip(a, b))


def main():
    assert not OUT.exists()
    p = json.loads(PRODUCER.read_text())
    heights = json.loads(HEIGHTS.read_text())
    assert p["passed"] and heights["passed"]
    inputs = {}
    for rel, digest in p["input_sha256"].items():
        path = ROOT / rel
        assert sha(path) == digest
        inputs[path.name] = json.loads(path.read_text())
    candidate = [x["source_index"] for x in heights["h12_candidate_blocks"]]
    indices = p["active_source_indices"]
    assert candidate == indices and len(indices) == len(set(indices)) == 21
    cache = inputs["actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"]
    assert cache["passed"] and [x["index"] for x in cache["entries"]] == indices
    for item in cache["entries"]:
        assert sha(ROOT / item["path"]) == item["sha256"]
    binder = inputs["actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"]
    image = inputs["actual-image-curvature-fourform-grade10-full38-stream-rank.json"]
    result = {}
    for branch in ("plus", "minus"):
        basis = binder["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 14 and rank(basis) == 14
        coordinate = [[Q(vector[i]) for vector in basis] for i in indices]
        witness = [[dot(row["row"], vector) for vector in basis]
                   for row in image["branches"][branch]["image_witnesses"]]
        cr, ir, joint = rank(coordinate), rank(witness), rank(coordinate + witness)
        assert (cr, ir) == (9, 3)
        assert joint == p["branches"][branch]["coordinate_plus_image_joint_rank"]
        assert (14-cr, joint-cr, cr+ir-joint) == (
            p["branches"][branch]["active_h12_coordinate_kernel_dimension"],
            p["branches"][branch]["nonnull_image_rank_on_complete_h12_coordinate_kernel"],
            p["branches"][branch]["coordinate_image_rowspace_intersection_dimension"])
        result[branch] = {"source_dimension": 14, "active_coordinate_rank": cr,
                          "active_coordinate_kernel_dimension": 14-cr,
                          "nonnull_image_witness_rank": ir, "joint_rank": joint,
                          "nonnull_image_rank_on_coordinate_kernel": joint-cr,
                          "rowspace_intersection_dimension": cr+ir-joint}
    report = {"schema": "p06-grade10-h12-active-coordinate-image-independent-audit-v1",
              "passed": True, "branches": result, "active_source_indices": indices,
              "bindings": {str(PRODUCER.relative_to(ROOT)): sha(PRODUCER),
                           str(HEIGHTS.relative_to(ROOT)): sha(HEIGHTS), **p["input_sha256"]},
              "scope": "Exact source-coordinate linear algebra on the certified selected 14D grade-ten subspace. Any h12 raw target factors through the 21 active coordinates, so the coordinate kernel is a source-only necessary bound. Nonzero normalized-nonnull Fhat image ranks on that kernel do not establish null-selector compatibility or full h12 correction cleanliness."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
