#!/usr/bin/env python3
"""Bind all twelve first-height-five grade-eight selector witnesses."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
H3 = BASE / "actual-image-curvature-fourform-grade8-h3-full8-necessary-binder-v1.json"
H3_DUALS = BASE / "actual-image-curvature-fourform-grade8-h3-three-primitive-circuit-duals-independent-v1.json"
FIVE = BASE / "actual-image-curvature-fourform-grade8-h5-five-row-necessary-binder-v1.json"
CIRCUITS = BASE / "actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json"
DUALS = BASE / "actual-image-curvature-fourform-grade8-h5-seven-circuit-duals-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-full12-necessary-binder-v1.json"
LITERALS = (296, 872, 10646, 386, 32771)
H5_INDICES = (8, 9, 10, 11, 12, 13, 29, 30, 31, 32, 40, 41)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [RANK, H3, H3_DUALS, FIVE, CIRCUITS, DUALS]
    rank, h3, h3_duals, five, circuits, duals = [json.loads(path.read_text())
                                                 for path in paths]
    assert all(item["passed"] for item in (rank, h3, h3_duals, five, circuits, duals))
    assert h3["selected_necessary_source_dimensions"][-1] == 35
    assert five["selected_necessary_source_dimensions_after_h3"][-1] == 30
    assert circuits["joint_first_h5_source_exact_rank"] == 12
    assert len(duals["rows"]) == 7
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
    for output in LITERALS:
        path = BASE / f"actual-image-curvature-fourform-grade8-h5-row0-{output}-dual-independent-v1.json"
        data = json.loads(path.read_text())
        assert data["passed"] and data["input"] == 0 and data["output"] == output
        row = [Fraction(0)] * 47
        for item in data["values"]:
            row[item["source_index"]] = Fraction(item["value"])
        h5_rows.append(row)
        paths.append(path)
    for index, item in enumerate(duals["rows"], 1):
        assert item["circuit"] == circuits["circuits"][index - 1]
        row = [Fraction(0)] * 47
        for source_index, value in item["source_values"]:
            row[source_index] = Fraction(value)
        assert [row[i] for i in H5_INDICES] == [Fraction(x) for x in
                                                circuits["source_responses"][index - 1]]
        h5_rows.append(row)
        for layer, counts in (("n4", [13286, 25932, 13286, 25932]),
                              ("n2", [836, 1733, 836, 1733])):
            producer_path = BASE / f"actual-image-curvature-fourform-grade8-h5-circuit{index}-{layer}-{'indexed' if layer == 'n4' else 'raw-screen'}-v1.json"
            audit_path = BASE / f"actual-image-curvature-fourform-grade8-h5-circuit{index}-{layer}-independent-v1.json"
            producer, audit = [json.loads(path.read_text()) for path in
                               (producer_path, audit_path)]
            assert producer["passed"] and audit["passed"]
            assert producer["circuit_index"] == index
            producer_rows = [x for x in producer["entries"] if "sector" in x]
            assert [x["target_weight_columns_scanned_until_first_hit"]
                    for x in producer_rows] == counts
            assert all(x["first_nonzero_raw_weight_basis"] is None for x in producer_rows)
            assert [x["raw_target_weight_columns"] for x in audit["entries"]] == counts
            assert all(x["all_rows_zero"] for x in audit["entries"])
            if layer == "n4":
                assert producer["full_raw_target_weight_basis_zero"]
                assert producer["entries"][-1]["unrestricted_physical_tensor_positive_control"]
            paths.extend((producer_path, audit_path))
    assert exact_rank([[row[i] for i in H5_INDICES] for row in h5_rows]) == 12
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
        assert ranks == list(range(12, 25))
        branch_ranks[branch] = ranks
    result = {
        "schema": "p06-grade8-h5-full12-necessary-binder-v1",
        "passed": True,
        "literal_rows": [[0, output] for output in LITERALS],
        "N0_null_circuits": circuits["circuits"],
        "h5_source_indices": list(H5_INDICES),
        "h5_source_exact_rank": 12,
        "ranks_by_branch_after_h3": branch_ranks,
        "selected_necessary_source_dimensions_after_h3": list(range(35, 22, -1)),
        "N4_raw_columns_per_circuit": 78436,
        "N2_raw_columns_per_circuit": 5138,
        "N0_real_columns_checked_per_circuit": 48,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "All twelve first-height-five source directions have selected correction-clean witnesses, leaving 23 source dimensions after C_sigma, h1, h3 and h5. Later heights, full selector, mixed grades, other parents and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branch_ranks)


if __name__ == "__main__":
    main()
