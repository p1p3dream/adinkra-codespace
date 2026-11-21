#!/usr/bin/env python3
"""Bind two newly selected N0-zero h7 literal rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-two-new-literal-full47-necessary-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = []

    def load(name):
        path = BASE / name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"]
        return data

    prior = load("actual-image-curvature-fourform-grade8-h7-row0-2450-full47-necessary-binder-v1.json")
    rank = load("actual-image-curvature-fourform-grade8-h7-three-new-n0-zero-source-rank-preflight-v1.json")
    partial = load("actual-image-curvature-fourform-grade8-h7-partial10-input0-outputs-v1.json")
    assert prior["selected_necessary_source_dimension_after_row2450"] == 11
    assert rank["ranks_by_branch"] == {"plus": [36, 37, 38, 38],
                                       "minus": [36, 37, 38, 38]}
    for output in (962, 2465):
        source = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json")
        n0 = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n0-type768-screen-v1.json")
        n2 = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n2-independent-v1.json")
        n4 = load(f"actual-image-curvature-fourform-grade8-h7-input0-output{output}-n4-indexed-v1.json")
        n4_audit = load(f"actual-image-curvature-fourform-grade8-h7-input0-output{output}-n4-independent-v1.json")
        n6 = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n6-full-weight-screen-v1.json")
        n6_audit = load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-n6-independent-v1.json")
        assert source["literal_row"] == [0, output] and source["source_channels_checked"] == 47
        values = {index: Fraction(value) for index, value in source["nonzero_source_values"]}
        for item in partial["rows"]:
            expected = Fraction(dict(item["full_output_numerator"]).get(output, 0), item["denominator"])
            assert values.get(item["source_index"], 0) == expected
        assert n0["literal_row"] == [0, output] and n0["N0_relevant_type768_zero"]
        assert n0["N0_type768_complex_columns_checked"] == 24
        assert [item["raw_target_weight_columns"] for item in n2["entries"]] == [836, 1733, 836, 1733]
        assert all(item["all_rows_zero"] for item in n2["entries"])
        assert n4["literal_row"] == [0, output] and n4["full_raw_target_weight_basis_zero"]
        assert [item["raw_target_weight_columns"] for item in n4_audit["entries"]] == [13286, 25932, 13286, 25932]
        assert all(item["all_rows_zero"] for item in n4_audit["entries"])
        assert n6["row"] == [0, output] and n6["full_raw_target_weight_basis_zero"]
        assert [item["target_weight_columns_scanned_until_first_hit"] for item in n6["entries"]] == [57415, 110271, 57415, 110271]
        assert [item["raw_target_weight_columns"] for item in n6_audit["entries"]] == [57415, 110271, 57415, 110271]
        assert all(item["all_rows_zero"] for item in n6_audit["entries"])
    result = {
        "schema": "p06-grade8-h7-two-new-literal-full47-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, 962], [0, 2465]],
        "ranks_by_branch_after_row2450": {branch: values[:3]
                                             for branch, values in rank["ranks_by_branch"].items()},
        "selected_necessary_source_dimension_after_two_rows": 9,
        "N6_independent_raw_columns_checked_per_row": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Two additional full-47 h7 literal rows with complete N6, N4, N2 and relevant N0 checks. The third tested N0-zero output 6275 adds no source rank. Full h7 selector and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
