#!/usr/bin/env python3
"""Exact global raw h14 rank on the certified grade-ten selected11 family."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, dot


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
JETS = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
JETS_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json"
ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
        for s, t in ((0, 296), (2452, 5259))]
ROW_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-raw-rowspan-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    receipts = {path: json.loads(path.read_text())
                for path in (BASIS, JETS, JETS_AUDIT, *ROWS, ROW_AUDIT)}
    assert all(receipt["passed"] for receipt in receipts.values())
    blocks = receipts[JETS]["active_h14_sources"]
    assert len(blocks) == 17
    live = [block["source_index"] for block in blocks if block["filtered_split_support"]]
    dead = [block["source_index"] for block in blocks if not block["filtered_split_support"]]
    assert live == [4, 5, 6, 7, 19, 20, 21, 22, 23, 31, 32]
    assert dead == [0, 8, 9, 24, 33, 36]
    for block in blocks:
        if block["source_index"] in dead:
            assert block["split_sha256"] == hashlib.sha256(b"").hexdigest()
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in vector]
                        for vector in receipts[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        assert len(source_basis) == 11 and rank(source_basis, 38) == 11
        coordinate_rows = [[vector[index] for vector in source_basis] for index in live]
        assert rank(coordinate_rows, 11) == 2
        pivot_indices = []
        pivot_rows = []
        for index, row in zip(live, coordinate_rows):
            if rank(pivot_rows + [row], 11) > len(pivot_rows):
                pivot_indices.append(index)
                pivot_rows.append(row)
        assert pivot_indices == [4, 7]
        raw_rows = [[dot([Fraction(x) for x in receipts[path]["full38_raw_target_row"]], vector)
                     for vector in source_basis] for path in ROWS]
        assert rank(raw_rows, 11) == 2
        assert rank(coordinate_rows + raw_rows, 11) == 2
        branches[sign] = {
            "selected_source_dimension": 11,
            "actual_live_channel_coordinate_rank": 2,
            "actual_live_channel_pivot_indices": pivot_indices,
            "two_literal_raw_target_rows": [[0, 296], [2452, 5259]],
            "literal_raw_target_rank": 2,
            "complete_all_input_all_output_raw_target_rank": 2,
            "global_raw_kernel_dimension": 9,
        }
    report = {
        "schema": "p06-grade10-h14-selected11-global-raw-rank-v1",
        "passed": True,
        "actual_live_h14_source_indices": live,
        "actual_zero_h14_source_indices": dead,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in receipts},
        "scope": "The complete h14 raw Fhat*T*right-Q operator-valued map on the certified selected11 source family factors through the eleven actual nonzero filtered source channels, whose coordinate matrix has exact rank two. Two independently replayed literal full-PBW rows give the matching lower bound, so the global raw rank is two for all inputs and all output charges in both branches. This is a source-factorization rank certificate, not an ambient correction quotient or selector exclusion. h12 and other heights remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
