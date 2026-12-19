#!/usr/bin/env python3
"""Finite formal-coordinate image bound across remaining grade10 heights."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-bound-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h26-cumulative-coordinate-image-preflight-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, inventory, binder, source, h12 = [json.loads(p.read_text()) for p in
                                                (MANIFEST, HEIGHTS, BINDER, SOURCE, H12)]
    assert all(x["passed"] for x in (manifest, inventory, binder, source, h12))
    columns = manifest["ordered_columns"]
    assert len(columns) == 38
    heights = defaultdict(list)
    for i, item in enumerate(columns):
        q, d, explicit = item["q"], item["formal_degree"], item["s_power"]
        for n in range(17):
            if not 0 <= d - n <= 16:
                continue
            numerator = q - 1 + n - d // 2
            if numerator % 2:
                continue
            order = numerator // 2
            if order >= explicit:
                heights[n + 2 * order].append({"source_index": i, "radical_degree": n,
                                                "s_order": order})
    assert {str(h): len(rows) for h, rows in heights.items()} == inventory["generic_block_count_by_height"]
    assert heights[12] == inventory["h12_candidate_blocks"]
    assert max(heights) == 26
    branch_data = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v]
                 for v in binder["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 14 and rank(basis, 38) == 14
        image = [[sum(Fraction(w["row"][i]) * v[i] for i in range(38)) for v in basis]
                 for w in source["branches"][sign]["image_witnesses"]]
        assert rank(image, 14) == 3
        active = set()
        table = []
        for height in range(12, 27, 2):
            fresh = sorted({x["source_index"] for x in heights[height]})
            active.update(fresh)
            rows = [[v[i] for v in basis] for i in sorted(active)]
            r = rank(rows, 14)
            joint = rank(rows + image, 14)
            table.append({"height": height, "formal_block_count": len(heights[height]),
                          "new_source_indices": fresh,
                          "cumulative_distinct_source_count": len(active),
                          "cumulative_coordinate_rank": r,
                          "coordinate_kernel_dimension": 14 - r,
                          "nonnull_image_rank_on_coordinate_kernel": joint - r,
                          "coordinate_image_rowspace_intersection_dimension": r + 3 - joint})
        assert [x["cumulative_coordinate_rank"] for x in table] == [9, 14, 14, 14, 14, 14, 14, 14]
        assert [x["nonnull_image_rank_on_coordinate_kernel"] for x in table] == (
            [3, 0, 0, 0, 0, 0, 0, 0] if sign == "plus" else
            [2, 0, 0, 0, 0, 0, 0, 0])
        assert table[0]["nonnull_image_rank_on_coordinate_kernel"] == h12["branches"][sign]["nonnull_image_rank_on_complete_h12_coordinate_kernel"]
        h14 = [[v[i] for v in basis] for i in sorted({x["source_index"] for x in heights[14]})]
        pivots, chosen = [], []
        for index in sorted({x["source_index"] for x in heights[14]}):
            row = [v[index] for v in basis]
            if rank(chosen + [row], 14) > len(chosen):
                pivots.append(index)
                chosen.append(row)
        assert pivots == [0, 4, 5, 6, 7, 8, 9, 24]
        branch_data[sign] = {"remaining_height_table": table,
                             "h14_standalone_coordinate_rank": rank(h14, 14),
                             "h14_coordinate_pivot_indices": pivots,
                             "h14_standalone_image_rank_on_coordinate_kernel": rank(h14 + image, 14) - rank(h14, 14)}
    result = {"schema": "p06-grade10-h12-h26-cumulative-coordinate-image-preflight-v1",
              "passed": True, "branches": branch_data,
              "earliest_formal_height_where_complete_image_exclusion_is_not_ruled_out": 14,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, HEIGHTS, BINDER, SOURCE, H12)},
              "scope": "Finite arithmetic preflight on the certified selected14D source kernel. Formal coordinate-zero implies actual filtered-jet zero, so the residual normalized-nonnull image ranks are rigorous lower bounds for any target rowspace formed only through these heights. At h14 the formal coordinate kernel is zero, which removes only this impossibility bound; actual h14 jets, full Fhat target, ambient correction quotient, and other heights remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
