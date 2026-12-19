#!/usr/bin/env python3
"""Exact inherited actual-jet injectivity on the selected 11D source plane."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SELECTED14 = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SELECTED11 = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
SELECTED11_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
COMMON = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
INJECTIVITY = BASE / "actual-image-curvature-fourform-grade10-h10-h12-h14-actual-jet-injectivity-independent-v1.json"
H10 = BASE / "actual-image-curvature-fourform-grade10-h10-full17-row1-3-dual-v1.json"
COORDINATE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-actual-h12-h14-injectivity-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (SELECTED14, SELECTED11, SELECTED11_AUDIT, COMMON, INJECTIVITY, H10, COORDINATE)
    s14, s11, audit, common, injection, h10, coordinate = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (s14, s11, audit, common, injection, h10, coordinate))
    branches = {}
    for sign in ("plus", "minus"):
        prior = [[Fraction(x) for x in vector] for vector in
                 s14["branches"][sign]["remaining_source_basis"]]
        current = [[Fraction(x) for x in vector] for vector in
                   s11["branches"][sign]["remaining_full38_source_basis"]]
        line = [Fraction(x) for x in common["branches"][sign]["primitive_full38_source_line"]]
        assert len(prior) == 14 and rank(prior, 38) == 14
        assert len(current) == 11 and rank(current, 38) == 11
        assert rank(prior + current, 38) == 14
        assert rank(prior + [line], 38) == 14
        assert rank(current + [line], 38) == 12
        assert injection["branches"][sign]["actual_h12_split_jet_rank"] == 9
        assert injection["branches"][sign]["actual_h14_split_jet_rank_on_h12_kernel"] == 4
        assert common["branches"][sign]["common_h12_h14_jet_kernel_dimension"] == 1
        response = sum(Fraction(h10["full38_raw_target_row"][i]) * line[i] for i in range(38))
        assert response == h10["branches"][sign]["common_jet_kernel_line_response"] != 0
        assert rank([[Fraction(x) for x in v]
                     for v in coordinate["branches"][sign]["image_witness_rows_on_selected11"]], 11) == 3
        branches[sign] = {
            "selected_source_dimension": 11,
            "actual_joint_h12_h14_source_jet_rank": 11,
            "actual_joint_source_jet_kernel_dimension": 0,
            "h12_coordinate_rank_on_selected11": 9,
            "h14_coordinate_rank_on_selected11": 5,
            "joint_formal_coordinate_rank_on_selected11": 11,
            "excluded_common_line_h10_raw_response": str(response),
            "nonnull_fhat_image_rank": 3,
        }
    report = {
        "schema": "p06-grade10-selected11-actual-h12-h14-injectivity-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Actual source-only jet injectivity on the independently selected11D grade10 common-A' source. On the prior14D, the exact joint h12/h14 actual-jet kernel was the one common line; the correction-clean h10 row is nonzero on that line, while selected11D lies inside its kernel. This does not prove any full-PBW target rank, ambient correction quotient, or selector exclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
