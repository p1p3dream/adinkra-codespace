#!/usr/bin/env python3
"""Bind corrected selected11 all-charge raw h12 and joint h14 ranks."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INPUT0 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
INPUT1 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-probe-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s, t in ((0, 296), (2452, 5259))]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    input0, input1, h14, basis = [json.loads(path.read_text())
                                 for path in (INPUT0, INPUT1, H14, BASIS)]
    h14_rows = [json.loads(path.read_text()) for path in H14_ROWS]
    assert all(receipt["passed"] for receipt in (input0, input1, h14, basis, *h14_rows))
    assert input0["all_output_charges_included"]
    branches = {}
    for sign in ("plus", "minus"):
        entry = input0["branches"][sign]
        selected = [[Fraction(x) for x in vector]
                    for vector in basis["branches"][sign]["remaining_full38_source_basis"]]
        assert rank(selected, 38) == 11
        h12_rows = [[Fraction(x) for x in row]
                    for row in entry["complete_input0_h12_pivot_rows_on_selected11"]]
        assert len(h12_rows) == rank(h12_rows, 11) == 8
        assert entry["complete_h12_source_coordinate_upper_rank"] == 9
        h14_projected = [[dot([Fraction(x) for x in receipt["full38_raw_target_row"]], vector)
                          for vector in selected] for receipt in h14_rows]
        assert rank(h12_rows + h14_projected, 11) == 10
        line = [int(x) for x in input1["branches"][sign]["primitive_full38_source_line"]]
        assert len(line) == 38 and any(line)
        assert rank(selected + [[Fraction(x) for x in line]], 38) == 11
        kernel = nullspace(h12_rows + h14_projected, 11)
        assert len(kernel) == 1
        reconstructed = [sum(kernel[0][j] * selected[j][i] for j in range(11))
                         for i in range(38)]
        assert rank([reconstructed, line], 38) == 1
        assert input1["branches"][sign]["outputs"]["0"]["support"] == 0
        witness = input1["branches"][sign]["outputs"]["1"]["first_nonzero_cells"]
        assert witness and witness[0][0] == 282 and witness[0][1] != 0
        branches[sign] = {
            "selected_source_dimension": 11,
            "h12_complete_source_coordinate_upper_rank": 9,
            "h12_input_zero_all_charge_raw_rank": 8,
            "h12_alternate_input_one_witness": witness[0],
            "h12_global_all_input_all_charge_raw_rank": 9,
            "h12_global_raw_kernel_dimension": 2,
            "nonnull_fhat_rank_on_h12_global_raw_kernel": 2,
            "h14_global_all_input_all_charge_raw_rank": 2,
            "joint_h12_h14_all_input_all_charge_raw_rank": 11,
            "joint_raw_kernel_dimension": 0,
        }
    report = {
        "schema": "p06-grade10-h12-h14-selected11-corrected-global-raw-binder-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (INPUT0, INPUT1, H14, BASIS, *H14_ROWS)},
        "scope": "Corrected complete all21 h12 source projection. On selected11, source-coordinate rank9 upper-bounds the full all-input/all-output h12 raw map; eight independent literal input-zero all-charge rows and one nonzero alternate-input row on their kernel attain rank9. Two exact h14 literal rows add the complementary two raw directions, so joint h12+h14 raw target is injective on selected11. This is raw target only, not a selector quotient: complete ambient h11/h13 correction images remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
