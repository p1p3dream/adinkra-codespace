#!/usr/bin/env python3
"""Bind the first correction-clean grade-eight height-five selector row."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H1 = BASE / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"
H3 = BASE / "actual-image-curvature-fourform-grade8-h3-full8-necessary-binder-v1.json"
H3_DUALS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
H3_N2_N0 = BASE / "actual-image-curvature-fourform-grade8-h3-row0-296-first-necessary-independent-v2.json"
H5_DUAL = BASE / "actual-image-curvature-fourform-grade8-h5-row0-296-dual-independent-v1.json"
H5_N4 = BASE / "actual-image-curvature-fourform-grade8-h5-input0-output296-n4-indexed-v1.json"
H5_N4_AUDIT = BASE / "actual-image-curvature-fourform-grade8-h5-input0-output296-n4-independent-v1.json"
H5_MINOR = BASE / "actual-image-curvature-fourform-grade8-h5-full12-input0-minor-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-first-row-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [RANK, H1, H3, H3_DUALS, H3_N2_N0, H5_DUAL, H5_N4,
             H5_N4_AUDIT, H5_MINOR]
    rank, h1, h3, h3_duals, lower, dual, n4, n4_audit, minor = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank, h1, h3, h3_duals, lower, dual, n4, n4_audit, minor))
    assert h3["selected_necessary_source_dimensions"][-1] == 35
    assert lower["literal_row"] == [0, 296]
    assert lower["N2_complete_raw_target_weight_columns"] == 5138
    assert lower["N0_type768_complex_columns_checked"] == 24
    assert n4["literal_row"] == [0, 296]
    assert n4["full_raw_target_weight_basis_zero"]
    assert [item["raw_target_weight_columns"] for item in n4_audit["entries"]] == [13286, 25932, 13286, 25932]
    assert dual["input"] == 0 and dual["output"] == 296
    assert minor["raw_source_rank"] == 12
    rows = []
    for output in (296, 872, 920, 10646, 38507):
        path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
        data = json.loads(path.read_text())
        assert data["passed"] and data["literal_row"] == [0, output]
        row = [Fraction(0)] * 47
        for index, value in data["source_values"]:
            row[index] = Fraction(value)
        rows.append(row)
        paths.append(path)
    for item in h3_duals["rows"]:
        row = [Fraction(0)] * 47
        for index, value in item["source_values"]:
            row[index] = Fraction(value)
        rows.append(row)
    assert exact_rank(rows) == 8
    h5_row = [Fraction(0)] * 47
    for item in dual["values"]:
        h5_row[item["source_index"]] = Fraction(item["value"])
    assert h5_row[29] == -30750720
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        h1_row = [0] * 47
        h1_row[28] = 1
        prefix = C + [h1_row]
        ranks = [exact_rank(C), exact_rank(prefix)]
        for row in rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        prefix.append(h5_row)
        ranks.append(exact_rank(prefix))
        assert ranks == list(range(3, 14))
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h5-first-row-necessary-binder-v1",
        "passed": True,
        "literal_row": [0, 296],
        "h5_source_values": [[item["source_index"], str(item["value"])]
                             for item in dual["values"]],
        "ranks_by_branch": branch_ranks,
        "selected_necessary_source_dimensions": list(range(44, 33, -1)),
        "N4_complete_raw_target_weight_columns": 78436,
        "N2_complete_raw_target_weight_columns": 5138,
        "N0_type768_complex_columns": 24,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "One correction-clean height-five row reduces the selected necessary grade-eight plane from 35 to 34 after C_sigma, h1 and all eight h3 directions. Eleven other first-h5 directions, later heights and the full selector remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
