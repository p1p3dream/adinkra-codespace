#!/usr/bin/env python3
"""Independent source-only binding of cumulative h10/h12/h14 injectivity."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected14-split-witness-independent-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json"
H10 = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-row1-3-dual-independent-v1.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h10-h12-h14-actual-jet-injectivity-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-h12-h14-actual-jet-injectivity-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (H12, H14, H10, LINE, PRODUCER)
    h12, h14, h10, line, producer = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (h12, h14, h10, line, producer))
    assert sorted(int(index) for index, support in h14["active_h14_split_supports"].items() if support == 0) == [0, 8, 9, 24, 33, 36]
    branches = {}
    for branch in ("plus", "minus"):
        assert h12["branches"][branch]["selected_split_cell_rank"] == 9
        assert h12["branches"][branch]["actual_h12_split_jet_kernel_dimension"] == 5
        assert h14["branches"][branch]["h14_split_rank_on_h12_kernel"] == 4
        assert h14["branches"][branch]["common_jet_kernel_dimension"] == 1
        assert h14["branches"][branch]["common_line_nonzero_indices"] == [0, 8, 9, 24, 33, 36]
        vector = line["branches"][branch]["primitive_full38_source_line"]
        assert [i for i, value in enumerate(vector) if value] == [0, 8, 9, 24, 33, 36]
        response = h10["common_line_responses"][branch]
        assert response != 0
        assert response == producer["branches"][branch]["h10_full_fhat_target_nonzero_on_remaining_line"]
        assert 9 + 4 + 1 == len(h12["branches"][branch].get("selected_source_basis", [None] * 14))
        branches[branch] = {"selected_source_dimension": 14,
                            "actual_h12_split_jet_rank": 9,
                            "actual_h14_split_jet_rank_on_h12_kernel": 4,
                            "h10_full_pwb_response_on_remaining_line": response,
                            "joint_actual_source_jet_rank": 14,
                            "joint_actual_source_jet_kernel_dimension": 0}
    result = {"schema": "p06-grade10-h10-h12-h14-actual-jet-injectivity-independent-v1",
              "passed": True, "branches": branches,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Independent source-only cumulative rank chain on the prior selected14D family: actual h12 split jets rank nine; actual h14 split jets rank four on their five-dimensional kernel; the sole remaining line has nonzero full-PBW h10 row. Therefore the joint source-jet map is injective. This does not infer selector compatibility, quotient image exclusion, or a complete grade-ten no-go."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
