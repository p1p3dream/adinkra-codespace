#!/usr/bin/env python3
"""Exact image-factor row in the nine-output h12 target module."""

import hashlib
import json
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace, dot


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
H12_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-image-factor-linear-algebra-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (H12, H12_AUDIT, BASIS, IMAGE)
    receipts = {path: json.loads(path.read_text()) for path in paths}
    assert all(item["passed"] for item in receipts.values())
    h12 = receipts[H12]
    assert h12["channel_target_rank_on_input0"] == 9
    indices = h12["source_pivot_indices"]
    outputs = h12["pivot_output_states"]
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in row]
                        for row in receipts[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        target_rows = [[sum(Fraction(value) * vector[index]
                            for index, value in zip(indices, row))
                        for vector in source_basis]
                       for row in h12["pivot_channel_rows"]]
        witness = [[Fraction(x) for x in row]
                   for row in receipts[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(target_rows, 11) == 9 and rank(witness, 11) == 3
        relations = nullspace([[target_rows[i][j] for i in range(9)] +
                               [-witness[k][j] for k in range(3)] for j in range(11)], 12)
        assert len(relations) == 1
        relation = relations[0]
        denominator = lcm(*(value.denominator for value in relation[:9]))
        weights = [int(value * denominator) for value in relation[:9]]
        divisor = gcd(*weights)
        weights = [value // divisor for value in weights]
        assert all(weights)
        selected_row = [sum(weight * target_rows[i][j]
                            for i, weight in enumerate(weights)) for j in range(11)]
        assert rank([selected_row], 11) == 1
        assert rank(target_rows + witness, 11) == 11
        assert rank([selected_row] + witness, 11) == 3
        kernel = nullspace([selected_row], 11)
        assert len(kernel) == 10
        image_rank = rank([[dot(row, vector) for vector in kernel]
                           for row in witness], 10)
        assert image_rank == 2
        branches[sign] = {
            "h12_input0_output_states": outputs,
            "primitive_integer_output_weights": weights,
            "selected_source_row": [str(value) for value in selected_row],
            "selected_row_rank": 1,
            "selected_row_kernel_dimension": 10,
            "nonnull_fhat_rank_before_row": 3,
            "nonnull_fhat_rank_on_selected_row_kernel": 2,
            "rowspace_intersection_dimension": 1,
        }
    report = {
        "schema": "p06-grade10-h12-selected11-image-factor-linear-algebra-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact rational source linear algebra identifies the unique one-dimensional intersection between the nine-output h12 raw target rowspace and the normalized-nonnull Fhat witness rowspace on selected11. A primitive integer nine-output functional cuts source dimension 11 to 10 and Fhat image rank three to two in each sign branch IF its complete ambient h11 correction row vanishes. This receipt does not establish that correction condition, selector compatibility, or full image exclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
