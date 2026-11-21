#!/usr/bin/env python3
"""Bind five independently correction-clean grade-eight height-five rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H3_DUALS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
H3_BINDER = BASE / "actual-image-curvature-fourform-grade8-h3-full8-necessary-binder-v1.json"
THREE = BASE / "actual-image-curvature-fourform-grade8-h5-three-row-necessary-binder-v1.json"
N0_ADDITIONAL = BASE / "actual-image-curvature-fourform-grade8-h5-two-additional-n0-independent-v1.json"
N0_QUOTIENT = BASE / "actual-image-curvature-fourform-grade8-h5-input0-n0-full-target-quotient-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-five-row-necessary-binder-v1.json"
OUTPUTS = (296, 872, 10646, 386, 32771)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [RANK, H3_DUALS, H3_BINDER, THREE, N0_ADDITIONAL, N0_QUOTIENT]
    rank, h3_duals, h3_binder, three, n0_additional, n0_quotient = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank, h3_duals, h3_binder, three, n0_additional, n0_quotient))
    assert three["selected_necessary_source_dimensions_after_h3"] == [35, 34, 33, 32]
    assert n0_quotient["N0_zero_literal_source_rank"] == 5
    assert [item["literal_row"] for item in n0_additional["rows"]] == [[0, 386], [0, 32771]]
    h3_rows = []
    for output in (296, 872, 920, 10646, 38507):
        path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
        data = json.loads(path.read_text())
        assert data["passed"]
        row = [Fraction(0)] * 47
        for index, value in data["source_values"]:
            row[index] = Fraction(value)
        h3_rows.append(row)
        paths.append(path)
    for item in h3_duals["rows"]:
        row = [Fraction(0)] * 47
        for index, value in item["source_values"]:
            row[index] = Fraction(value)
        h3_rows.append(row)
    assert exact_rank(h3_rows) == 8
    h5_rows = []
    for output in OUTPUTS:
        dual_path = BASE / f"actual-image-curvature-fourform-grade8-h5-row0-{output}-dual-independent-v1.json"
        n4_path = BASE / f"actual-image-curvature-fourform-grade8-h5-input0-output{output}-n4-indexed-v1.json"
        n4_audit_path = BASE / f"actual-image-curvature-fourform-grade8-h5-input0-output{output}-n4-independent-v1.json"
        if output in (386, 32771):
            n2_path = BASE / f"actual-image-curvature-fourform-grade8-h5-row0-{output}-n2-independent-v1.json"
            n2_data = json.loads(n2_path.read_text())
            assert n2_data["passed"]
            assert [item["raw_target_weight_columns"] for item in n2_data["entries"]] == [836, 1733, 836, 1733]
            assert all(item["all_rows_zero"] for item in n2_data["entries"])
            paths.append(n2_path)
        else:
            lower_path = BASE / f"actual-image-curvature-fourform-grade8-h3-row0-{output}-first-necessary-independent-v2.json"
            lower = json.loads(lower_path.read_text())
            assert lower["passed"] and lower["N2_complete_raw_target_weight_columns"] == 5138
            assert lower["N0_type768_complex_columns_checked"] == 24
            paths.append(lower_path)
        dual, n4, n4_audit = [json.loads(path.read_text()) for path in
                              (dual_path, n4_path, n4_audit_path)]
        assert all(item["passed"] for item in (dual, n4, n4_audit))
        assert dual["input"] == 0 and dual["output"] == output
        assert n4["literal_row"] == [0, output] and n4["full_raw_target_weight_basis_zero"]
        assert [item["raw_target_weight_columns"] for item in n4_audit["entries"]] == [13286, 25932, 13286, 25932]
        row = [Fraction(0)] * 47
        for item in dual["values"]:
            row[item["source_index"]] = Fraction(item["value"])
        h5_rows.append(row)
        paths.extend((dual_path, n4_path, n4_audit_path))
    assert exact_rank(h5_rows) == 5
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        h1 = [0] * 47
        h1[28] = 1
        prefix = C + [h1] + h3_rows
        assert exact_rank(prefix) == 12
        ranks = [12]
        for row in h5_rows:
            prefix.append(row)
            ranks.append(exact_rank(prefix))
        assert ranks == [12, 13, 14, 15, 16, 17]
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h5-five-row-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, output] for output in OUTPUTS],
        "h5_source_exact_rank": 5,
        "ranks_by_branch_after_h3": branch_ranks,
        "selected_necessary_source_dimensions_after_h3": [35, 34, 33, 32, 31, 30],
        "N4_complete_raw_target_weight_columns_per_row": 78436,
        "N2_complete_raw_target_weight_columns_per_row": 5138,
        "N0_type768_complex_columns_per_row": 24,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Five correction-clean first-height-five rows reduce the selected necessary plane from 35 to 30. Seven first-h5 directions, later heights, full selector and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
