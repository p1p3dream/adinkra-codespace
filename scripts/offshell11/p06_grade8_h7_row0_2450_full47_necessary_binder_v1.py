#!/usr/bin/env python3
"""Bind the h7 row 0 to 2450 after complete ambient replays."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-row0-2450-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    names = [
        "actual-image-curvature-fourform-grade8-h7-row0-2-full47-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade8-h7-row0-2450-source-rank-preflight-v1.json",
        "actual-image-curvature-fourform-grade8-h7-row0-2450-full47-dual-probe-h7-v1.json",
        "actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json",
        "actual-image-curvature-fourform-grade8-h5-input0-n0-full-response-matrix-v1.json",
        "actual-image-curvature-fourform-grade8-h5-input0-n0-full-target-quotient-v1.json",
        "actual-image-curvature-fourform-grade8-h7-row0-2450-n2-independent-v1.json",
        "actual-image-curvature-fourform-grade8-h7-input0-output2450-n4-indexed-v1.json",
        "actual-image-curvature-fourform-grade8-h7-input0-output2450-n4-independent-v1.json",
        "actual-image-curvature-fourform-grade8-h7-row0-2450-n6-full-weight-screen-v1.json",
        "actual-image-curvature-fourform-grade8-h7-row0-2450-n6-independent-v1.json",
    ]
    paths = [BASE / name for name in names]
    prior, rank, source, partial, n0_matrix, n0_quotient, n2, n4, n4_audit, n6, n6_audit = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (prior, rank, source, partial, n0_matrix, n0_quotient, n2, n4, n4_audit, n6, n6_audit))
    assert prior["selected_necessary_source_dimension_after_row2"] == 12
    assert rank["ranks_by_branch"] == {"plus": [35, 36], "minus": [35, 36]}
    assert source["literal_row"] == [0, 2450] and source["source_channels_checked"] == 47
    full = {index: Fraction(value) for index, value in source["nonzero_source_values"]}
    for item in partial["rows"]:
        expected = Fraction(dict(item["full_output_numerator"]).get(2450, 0), item["denominator"])
        assert full.get(item["source_index"], 0) == expected
    assert 2450 in n0_quotient["N0_zero_literal_outputs"]
    i = n0_matrix["output_states"].index(2450)
    count = len(n0_matrix["output_states"])
    assert len(n0_matrix["N0_real_columns"]) == 48
    assert all(Fraction(row[i]) == Fraction(row[count + i]) == 0
               for row in n0_matrix["N0_real_columns"])
    assert [entry["raw_target_weight_columns"] for entry in n2["entries"]] == [836, 1733, 836, 1733]
    assert all(entry["all_rows_zero"] for entry in n2["entries"])
    assert n4["literal_row"] == [0, 2450] and n4["full_raw_target_weight_basis_zero"]
    assert [entry["raw_target_weight_columns"] for entry in n4_audit["entries"]] == [13286, 25932, 13286, 25932]
    assert all(entry["all_rows_zero"] for entry in n4_audit["entries"])
    assert n6["row"] == [0, 2450] and n6["full_raw_target_weight_basis_zero"]
    assert [entry["target_weight_columns_scanned_until_first_hit"] for entry in n6["entries"]] == [57415, 110271, 57415, 110271]
    assert [entry["raw_target_weight_columns"] for entry in n6_audit["entries"]] == [57415, 110271, 57415, 110271]
    assert all(entry["all_rows_zero"] for entry in n6_audit["entries"])
    result = {
        "schema": "p06-grade8-h7-row0-2450-full47-necessary-binder-v1",
        "passed": True,
        "literal_row": [0, 2450],
        "ranks_by_branch_after_row2": rank["ranks_by_branch"],
        "selected_necessary_source_dimension_after_row2450": 11,
        "N0_real_columns_checked": 48,
        "N2_raw_columns_checked": 5138,
        "N4_independent_raw_columns_checked": 78436,
        "N6_independent_raw_columns_checked": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "One additional full-47 h7 literal row with complete N6, N4, N2 and N0 ambient checks. Full h7 selector, other grades and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
