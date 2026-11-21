#!/usr/bin/env python3
"""Exact joint necessary grade-eight h1 plus three h3 rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
ROWS = (296, 872, 920)
OUT = BASE / "actual-image-curvature-fourform-grade8-h3-three-row-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(matrix):
    a, b, c = matrix
    return (a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


def main():
    assert not OUT.exists()
    rank_data = json.loads(RANK.read_text())
    h1 = json.loads(H1.read_text())
    assert rank_data["passed"] and h1["passed"]
    row_data = []
    paths = [RANK, H1]
    for output in ROWS:
        path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
        dual_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-dual-independent-v1.json"
        n2_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-n2-independent-v1.json"
        data, dual, n2 = [json.loads(p.read_text()) for p in (path, dual_path, n2_path)]
        assert data["passed"] and dual["passed"] and n2["passed"]
        assert data["literal_row"] == [0, output]
        assert data["N2_complete_raw_target_weight_columns"] == 5138
        assert data["N0_type768_complex_columns_checked"] == 24
        assert data["N0_type768_real_imag_zero_checks"] == 48
        assert data["N0_one_record_mutation_canary"]["one_record_delta"] != ["0", "0"]
        row = [Fraction(0)] * 47
        for index, value in data["source_values"]:
            row[index] = Fraction(value)
        assert all(row[index] == 0 for index in (17, 18, 19, 20, 21, 28))
        assert [row[index] for index in (34, 35, 36)] == [
            Fraction(item["value"]) for item in dual["values"][5:]]
        row_data.append(row)
        paths.extend((path, dual_path, n2_path))
    minor = determinant3([[row[index] for index in (34, 35, 36)] for row in row_data])
    assert minor == -46815448997560320000
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank_data["branches"][branch]["C_witnesses"]]
        h1_row = [0] * 47
        h1_row[28] = 1
        prefix = C + [h1_row]
        ranks = [exact_rank(C), exact_rank(prefix)]
        for row in row_data:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == [3, 4, 5, 6, 7]
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h3-three-row-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, output] for output in ROWS],
        "h3_source_indices": [17, 18, 19, 20, 21, 34, 35, 36],
        "h3_nonzero_source_indices_on_these_rows": [34, 35, 36],
        "h3_three_by_three_minor": str(minor),
        "ranks_by_branch": branch_ranks,
        "selected_necessary_source_dimensions": [44, 43, 42, 41, 40],
        "ambient_N2_raw_columns_per_row": 5138,
        "ambient_N0_type768_complex_columns_per_row": 24,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Three exact correction-clean first-h3 rows jointly eliminate the three dressed h3 directions after the h1 gate. The five primitive first-h3 channels, later heights, full selector, mixed grades and parent existence remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks, flush=True)


if __name__ == "__main__":
    main()
