#!/usr/bin/env python3
"""Bind five correction-clean grade-eight h3 rows to the exact source rank."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
N0 = BASE / "actual-image-curvature-fourform-grade8-h3-input0-n0-full-target-quotient-v1.json"
SCREEN = BASE / "actual-image-curvature-fourform-grade8-h3-input0-primitive10646-38507-n2-raw-screen-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-five-row-necessary-binder-v1.json"
ROWS = (296, 872, 920, 10646, 38507)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(a):
    x, y, z = a
    return (x[0] * (y[1] * z[2] - y[2] * z[1])
            - x[1] * (y[0] * z[2] - y[2] * z[0])
            + x[2] * (y[0] * z[1] - y[1] * z[0]))


def main():
    assert not OUT.exists()
    rank, h1, n0, screen = [json.loads(p.read_text()) for p in (RANK, H1, N0, SCREEN)]
    assert all(item["passed"] for item in (rank, h1, n0, screen))
    assert n0["N0_exact_rank"] == 48
    assert n0["N0_plus_eight_source_exact_rank"] == 56
    assert [item["first_nonzero_raw_weight_basis"] for item in screen["entries"]
            if "sector" in item] == [None] * 8
    paths = [RANK, H1, N0, SCREEN]
    source_rows = []
    for output in ROWS:
        receipt_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
        dual_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-dual-independent-v1.json"
        n2_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-n2-independent-v1.json"
        receipt, dual, n2 = [json.loads(p.read_text()) for p in (receipt_path, dual_path, n2_path)]
        assert all(item["passed"] for item in (receipt, dual, n2))
        assert receipt["literal_row"] == [0, output]
        assert receipt["N2_complete_raw_target_weight_columns"] == 5138
        assert receipt["N0_type768_complex_columns_checked"] == 24
        assert receipt["N0_type768_real_imag_zero_checks"] == 48
        assert receipt["N0_one_record_mutation_canary"]["one_record_delta"] != ["0", "0"]
        assert [item["raw_target_weight_columns"] for item in n2["entries"]] == [836, 1733, 836, 1733]
        row = [Fraction(0)] * 47
        for index, value in receipt["source_values"]:
            row[index] = Fraction(value)
        assert row[28] == 0
        assert [row[item["source_index"]] for item in dual["values"]] == [
            Fraction(item["value"]) for item in dual["values"]]
        source_rows.append(row)
        paths.extend((receipt_path, dual_path, n2_path))
    dressed_minor = determinant3([[row[i] for i in (34, 35, 36)] for row in source_rows[:3]])
    primitive_minor = (source_rows[3][17] * source_rows[4][18]
                       - source_rows[3][18] * source_rows[4][17])
    assert dressed_minor == -46815448997560320000
    assert primitive_minor == -3951763200000000
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        h1_row = [0] * 47
        h1_row[28] = 1
        prefix = C + [h1_row]
        ranks = [exact_rank(C), exact_rank(prefix)]
        for row in source_rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == [3, 4, 5, 6, 7, 8, 9]
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h3-five-row-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, output] for output in ROWS],
        "dressed_three_by_three_minor": str(dressed_minor),
        "primitive_two_by_two_minor_indices": [17, 18],
        "primitive_two_by_two_minor": str(primitive_minor),
        "ranks_by_branch": branch_ranks,
        "selected_necessary_source_dimensions": [44, 43, 42, 41, 40, 39, 38],
        "ambient_N2_raw_columns_per_row": 5138,
        "ambient_N0_type768_complex_columns_per_row": 24,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (*paths, Path(__file__))},
        "scope": "Five correction-clean first-height-three rows eliminate three dressed and two primitive directions. Three primitive first-height-three channels, later heights and the full selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
