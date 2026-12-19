#!/usr/bin/env python3
"""Rank-chain binder for the selected h10/h12/h14 actual source jets."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-actual-jet-rank-selected14-v1.json"
H12_COORD = BASE / "actual-image-curvature-fourform-grade10-h12-active-coordinate-image-bound-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
H10 = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-row1-3-dual-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-h12-h14-actual-jet-injectivity-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    h12, coord, h14, line, h10 = [json.loads(p.read_text()) for p in
                                   (H12, H12_COORD, H14, LINE, H10)]
    assert all(x["passed"] for x in (h12, coord, h14, line, h10))
    branches = {}
    for sign in ("plus", "minus"):
        h12_rank = h12["branches"][sign]["actual_h12_source_jet_rank_on_selected14"]
        assert h12_rank == coord["branches"][sign]["active_h12_coordinate_rank"] == 9
        assert h12["branches"][sign]["actual_h12_jet_kernel_dimension"] == 5
        h14_rank = h14["branches"][sign]["h14_split_rank_on_h12_kernel"]
        assert h14_rank == 4
        assert line["branches"][sign]["common_h12_h14_jet_kernel_dimension"] == 1
        response = h10["common_line_responses"][sign]
        assert response != 0
        branches[sign] = {"selected_source_dimension": 14,
                          "actual_h12_jet_rank": h12_rank,
                          "actual_h14_jet_rank_on_h12_kernel": h14_rank,
                          "h10_full_fhat_target_nonzero_on_remaining_line": response,
                          "h10_source_jet_rank_on_remaining_line_at_least": 1,
                          "joint_actual_h10_h12_h14_source_jet_rank": 14,
                          "joint_actual_source_jet_kernel_dimension": 0}
    result = {"schema": "p06-grade10-h10-h12-h14-actual-jet-injectivity-v1",
              "passed": True, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (H12, H12_COORD, H14, LINE, H10)},
              "scope": "Exact source-jet rank chain on the selected14D kernel. Actual h12 split jets rank nine, actual h14 jets rank four on their five-dimensional kernel, and a full unfiltered Fhat h10 target is nonzero on the remaining line, forcing its h10 source jet nonzero. Thus the cumulative actual source-jet map is injective on this selected14D span. This is not a selector quotient or image exclusion: ambient corrections and all full target rows remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
