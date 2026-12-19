#!/usr/bin/env python3
"""Two complementary raw Fhat image factors in the corrected h12+h14 row basis."""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INPUT0 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
INPUT1 = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
GLOBAL = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-independent-v1.json"
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s, t in ((0, 296), (2452, 5259))]
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    files = (INPUT0, INPUT1, BASIS, IMAGE, FACTOR, GLOBAL, *H14_ROWS)
    a, b, basis, image, first, global_rank, h0, h1 = [json.loads(path.read_text()) for path in files]
    assert all(item["passed"] for item in (a, b, basis, image, first, global_rank, h0, h1))
    literal_rows = [[0, state] for state in a["branches"]["plus"]["complete_input0_h12_pivot_outputs"]]
    literal_rows += [[1, 282], [0, 296], [2452, 5259]]
    assert len(literal_rows) == 11
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in row]
                        for row in basis["branches"][sign]["remaining_full38_source_basis"]]
        target_rows = [[Fraction(x) for x in row] for row in
                       a["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        target_rows.append([Fraction(x) for x in b["branches"][sign]["projected_row_on_selected11"]])
        target_rows.extend([[dot([Fraction(x) for x in receipt["full38_raw_target_row"]], vector)
                             for vector in source_basis] for receipt in (h0, h1)])
        assert len(target_rows) == rank(target_rows, 11) == 11
        first_row = [Fraction(x) for x in first["branches"][sign]["selected11_source_row"]]
        witness = [[Fraction(x) for x in row] for row in
                   image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank([first_row, witness[0], witness[1]], 11) == 3
        factors = []
        for index in (0, 1):
            row = witness[index]
            kernel = nullspace(list(zip(*(target_rows + [[-x for x in row]]))), 12)
            assert len(kernel) == 1 and kernel[0][-1] != 0
            coefficients = [value / kernel[0][-1] for value in kernel[0][:-1]]
            assert [sum(coefficients[i] * target_rows[i][j] for i in range(11))
                    for j in range(11)] == row
            denominator = math.lcm(*(value.denominator for value in coefficients))
            integers = [int(value * denominator) for value in coefficients]
            common = math.gcd(*integers)
            integers = [value // common for value in integers]
            scale = Fraction(denominator, common)
            assert [sum(integers[i] * target_rows[i][j] for i in range(11))
                    for j in range(11)] == [scale * x for x in row]
            assert integers[9] and integers[10]
            factors.append({
                "nonnull_fhat_witness_index": index,
                "primitive_integer_target_weights": integers,
                "h12_weights": integers[:9],
                "h14_weights": integers[9:],
                "nonnull_witness_scale": str(scale),
            })
        branches[sign] = {"literal_rows": literal_rows, "remaining_image_factors": factors,
                          "joint_three_image_factor_rank": 3}
    report = {
        "schema": "p06-grade10-selected11-remaining-image-factors-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in files},
        "scope": "Exact raw-target decomposition of two complementary normalized-nonnull Fhat image coordinates in the complete 11-row h12+h14 target basis, after the first h12-only image factor. Each target functional has an h12 component and an h14 component. For a selector consequence, the h12 component must annihilate every ambient h11 correction and the h14 component must independently annihilate every ambient h13 correction. No such ambient statement is made here.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
