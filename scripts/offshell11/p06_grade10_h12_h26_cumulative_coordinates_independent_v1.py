#!/usr/bin/env python3
"""Independent finite-height source-coordinate and Fhat image-rank replay."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-h26-cumulative-coordinate-image-preflight-v1.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h26-cumulative-coordinates-independent-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Q(x) for x in row]
        for p, old in sorted(pivots.items()):
            if row[p]:
                a = row[p]
                row = [x - a*y for x, y in zip(row, old)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is not None:
            a = row[p]
            pivots[p] = [x/a for x in row]
    return len(pivots)


def dot(a, b):
    return sum(Q(x)*Q(y) for x, y in zip(a, b))


def main():
    assert not OUT.exists()
    p = json.loads(PRODUCER.read_text())
    heights = json.loads(HEIGHTS.read_text())
    manifest = json.loads(MANIFEST.read_text())
    assert p["passed"] and heights["passed"] and manifest["passed"]
    inputs = {}
    for rel, digest in p["input_sha256"].items():
        path = ROOT / rel
        assert sha(path) == digest
        inputs[path.name] = json.loads(path.read_text())
    binder = inputs["actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"]
    image = inputs["actual-image-curvature-fourform-grade10-full38-stream-rank.json"]
    blocks = {}
    for height in range(12, 27, 2):
        found = []
        for index, item in enumerate(manifest["ordered_columns"]):
            degree = item["formal_degree"]
            q, explicit_s = item["q"], item["s_power"]
            for n in range(17):
                if n > degree or degree-n > 16:
                    continue
                twice = q - 1 + n - degree//2
                if twice & 1:
                    continue
                ord_s = twice//2
                if ord_s < explicit_s:
                    continue
                if n + 2*ord_s == height:
                    found.append(index)
        blocks[height] = found
    assert {str(h): len(v) for h, v in blocks.items()} == {
        str(h): heights["generic_block_count_by_height"][str(h)] for h in blocks}
    result = {}
    for branch in ("plus", "minus"):
        basis = binder["branches"][branch]["remaining_source_basis"]
        assert len(basis) == rank(basis) == 14
        image_rows = [[dot(w["row"], v) for v in basis]
                      for w in image["branches"][branch]["image_witnesses"]]
        assert rank(image_rows) == 3
        cumulative = set()
        table = []
        for entry in p["branches"][branch]["remaining_height_table"]:
            h = entry["height"]
            assert blocks[h] == entry["new_source_indices"]
            cumulative.update(blocks[h])
            coordinate = [[Q(v[i]) for v in basis] for i in sorted(cumulative)]
            cr = rank(coordinate)
            joint = rank(coordinate + image_rows)
            assert cr == entry["cumulative_coordinate_rank"]
            assert 14-cr == entry["coordinate_kernel_dimension"]
            assert joint-cr == entry["nonnull_image_rank_on_coordinate_kernel"]
            assert cr+3-joint == entry["coordinate_image_rowspace_intersection_dimension"]
            table.append({"height": h, "new_blocks": len(blocks[h]),
                          "cumulative_coordinate_rank": cr,
                          "image_rank_on_coordinate_kernel": joint-cr})
        h14 = []
        pivots = []
        for index in blocks[14]:
            row = [Q(v[index]) for v in basis]
            if rank(h14 + [row]) > len(h14):
                h14.append(row)
                pivots.append(index)
        assert len(h14) == p["branches"][branch]["h14_standalone_coordinate_rank"] == 8
        assert pivots == p["branches"][branch]["h14_coordinate_pivot_indices"]
        assert rank(h14 + image_rows)-rank(h14) == p["branches"][branch]["h14_standalone_image_rank_on_coordinate_kernel"]
        result[branch] = {"table": table, "h14_standalone_rank": 8,
                          "h14_greedy_coordinate_pivot_indices": pivots,
                          "h14_standalone_image_rank_on_kernel": rank(h14 + image_rows)-8}
    assert p["earliest_formal_height_where_complete_image_exclusion_is_not_ruled_out"] == 14
    report = {"schema": "p06-grade10-h12-h26-cumulative-coordinates-independent-v1",
              "passed": True, "branches": result,
              "bindings": {str(PRODUCER.relative_to(ROOT)): sha(PRODUCER),
                           str(HEIGHTS.relative_to(ROOT)): sha(HEIGHTS),
                           str(MANIFEST.relative_to(ROOT)): sha(MANIFEST), **p["input_sha256"]},
              "scope": "Independent finite active-degree arithmetic and exact source-coordinate/Fhat witness ranks on the selected14D grade-ten subspace. The h12+h14 formal coordinate map is injective, making image exclusion algebraically possible at h14; this is not an actual filtered-jet, target, ambient-correction or selector result."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
