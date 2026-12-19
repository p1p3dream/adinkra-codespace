#!/usr/bin/env python3
"""Bind the corrected h7 row 0 to 2 after complete ambient checks."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-row0-2-full47-necessary-binder-v1.json"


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

    def vector(data):
        assert data["source_channels_checked"] == 47
        row = [Fraction(0)] * 47
        for index, value in data["nonzero_source_values"]:
            row[index] = Fraction(value)
        return row

    prior = load("actual-image-curvature-fourform-grade8-h7-three-circuit-full47-necessary-binder-v1.json")
    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json")
    source = load("actual-image-curvature-fourform-grade8-h7-row0-2-full47-dual-probe-h7-v1.json")
    n0 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n0-type768-screen-v1.json")
    n2 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n2-independent-v1.json")
    n4 = load("actual-image-curvature-fourform-grade8-h7-input0-output2-n4-indexed-v1.json")
    n4_audit = load("actual-image-curvature-fourform-grade8-h7-input0-output2-n4-independent-v1.json")
    n6 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n6-full-weight-screen-v1.json")
    n6_audit = load("actual-image-curvature-fourform-grade8-h7-row0-2-n6-independent-v1.json")
    assert prior["selected_necessary_source_dimension_after_three_circuits"] == 13
    assert source["literal_row"] == [0, 2] and source["radical_height"] == 7
    assert n0["literal_row"] == [0, 2] and n0["N0_relevant_type768_zero"]
    assert n0["N0_type768_complex_columns_checked"] == 24
    assert [item["raw_target_weight_columns"] for item in n2["entries"]] == [836, 1733, 836, 1733]
    assert all(item["all_rows_zero"] for item in n2["entries"])
    assert n4["literal_row"] == [0, 2] and n4["full_raw_target_weight_basis_zero"]
    assert [item["raw_target_weight_columns"] for item in n4_audit["entries"]] == [13286, 25932, 13286, 25932]
    assert all(item["all_rows_zero"] for item in n4_audit["entries"])
    assert n6["row"] == [0, 2] and n6["full_raw_target_weight_basis_zero"]
    assert [item["target_weight_columns_scanned_until_first_hit"] for item in n6["entries"]] == [57415, 110271, 57415, 110271]
    assert [item["raw_target_weight_columns"] for item in n6_audit["entries"]] == [57415, 110271, 57415, 110271]
    assert all(item["all_rows_zero"] for item in n6_audit["entries"])

    h1 = [vector(load("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json"))]
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json")))
    for index in range(1, 4):
        h3.append(vector(load(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json")))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json")))
    for index in range(1, 8):
        h5.append(vector(load(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json")))
    h7 = [vector(load(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json"))
          for output in (296, 872, 10646, 386, 32771, 920, 38507)]
    circuits = [vector(load(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json"))
                for index in range(1, 4)]
    row2 = vector(source)
    branch_ranks = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        base = C + h1 + h3 + h5 + h7 + circuits
        assert exact_rank(base) == 34
        assert exact_rank(base + [row2]) == 35
        branch_ranks[branch] = [34, 35]
    result = {
        "schema": "p06-grade8-h7-row0-2-full47-necessary-binder-v1",
        "passed": True,
        "literal_row": [0, 2],
        "ranks_by_branch_after_three_circuits": branch_ranks,
        "selected_necessary_source_dimension_after_row2": 12,
        "N6_independent_raw_columns_checked": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "One additional full-47 h7 literal row with complete N6, N4, N2 and relevant N0 correction checks. Full h7 selector, other grades and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
