#!/usr/bin/env python3
"""Compact exact joint h12/h14 raw target injection on selected11."""

import hashlib
import json
from fractions import Fraction
from math import lcm
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank, dot


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-v1.json"
H14_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s, t in ((0, 296), (2452, 5259))]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-injectivity-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bareiss(a):
    matrix = [row[:] for row in a]
    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    sign = 1
    previous = 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if matrix[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign = -sign
        value = matrix[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = matrix[i][j] * value - matrix[i][k] * matrix[k][j]
                assert numerator % previous == 0
                matrix[i][j] = numerator // previous
        for i in range(k + 1, n):
            matrix[i][k] = 0
        previous = value
    return sign * matrix[-1][-1]


def main():
    assert not OUT.exists()
    paths = (H12, H14, H14_AUDIT, BASIS, IMAGE, *H14_ROWS)
    receipts = {path: json.loads(path.read_text()) for path in paths}
    assert all(receipt["passed"] for receipt in receipts.values())
    assert receipts[H12]["channel_target_rank_on_input0"] == 9
    assert receipts[H14]["branches"]["plus"]["complete_all_input_all_output_raw_target_rank"] == 2
    h12_indices = receipts[H12]["source_pivot_indices"]
    assert h12_indices == [1, 2, 3, 10, 11, 12, 15, 17, 26]
    h12_outputs = receipts[H12]["pivot_output_states"]
    assert len(h12_outputs) == 9
    results = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in row]
                        for row in receipts[BASIS]["branches"][sign]["remaining_full38_source_basis"]]
        assert len(source_basis) == 11 and rank(source_basis, 38) == 11
        h12_rows = [[sum(Fraction(value) * vector[index]
                         for index, value in zip(h12_indices, channel_row))
                     for vector in source_basis]
                    for channel_row in receipts[H12]["pivot_channel_rows"]]
        h14_rows = [[dot([Fraction(x) for x in receipts[path]["full38_raw_target_row"]], vector)
                     for vector in source_basis] for path in H14_ROWS]
        matrix = h12_rows + h14_rows
        assert rank(h12_rows, 11) == 9
        assert rank(h14_rows, 11) == 2
        assert rank(matrix, 11) == 11
        denominators = [lcm(*(value.denominator for value in (row[j] for row in matrix)))
                        for j in range(11)]
        integer_matrix = [[int(value * denominators[j]) for j, value in enumerate(row)]
                          for row in matrix]
        determinant = bareiss(integer_matrix)
        assert determinant != 0
        witness = [[Fraction(x) for x in row]
                   for row in receipts[IMAGE]["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(witness, 11) == 3
        results[sign] = {
            "h12_nine_literal_rows_rank": 9,
            "h14_two_literal_rows_rank": 2,
            "joint_literal_rows_rank": 11,
            "joint_raw_kernel_dimension": 0,
            "integer_column_denominators": [str(x) for x in denominators],
            "integer_scaled_eleven_by_eleven_determinant": str(determinant),
            "nonnull_fhat_image_rank_before_raw_rows": 3,
        }
    report = {
        "schema": "p06-grade10-h12-h14-selected11-joint-raw-injectivity-v1",
        "passed": True,
        "h12_literal_rows": [[0, output] for output in h12_outputs],
        "h14_literal_rows": [[0, 296], [2452, 5259]],
        "branches": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Eleven exact full-PBW literal raw target rows, nine at h12 and two at h14, form an invertible matrix on the certified selected11 source space in both branches. The h12 input-zero scan includes all output Fock charges; the h14 rank-two upper and lower certificate is global over all inputs and charges. This is raw target injectivity, not a correction quotient. Ambient h11 and h13 correction images, full selector compatibility, other source grades and mixed grades remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
