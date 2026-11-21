#!/usr/bin/env python3
"""Bind six correction-clean h4 rows to the selected eight-dimensional source space."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
NAMES = {
    "target": "actual-image-curvature-fourform-grade10-selected8-h4-input0-fulloutput-v1.json",
    "target_independent": "actual-image-curvature-fourform-grade10-selected8-h4-fulloutput-independent-v1.json",
    "n1": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n1-ambient-rank-v1.json",
    "n1_independent": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n1-ambient-independent-v1.json",
    "n3": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n3-ambient-rank-v1.json",
    "n3_independent": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-n3-ambient-independent-v1.json",
    "controls": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-unrestricted-controls-v1.json",
    "controls_independent": "actual-image-curvature-fourform-grade10-selected8-h4-six-row-controls-independent-v1.json",
    "residual": "actual-image-curvature-fourform-grade10-selected8-h4-conditional-residual2-height-preflight-v1.json",
    "selected8": "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json",
    "allcharge": "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-v2.json",
    "allcharge_independent": "actual-image-curvature-fourform-grade10-full38-allcharge-selected8-rank-independent-v1.json",
}
OUT = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-necessary-binder-v1.json"
OUTPUTS = [872, 920, 962, 1976, 2018, 2996]


def rank(rows: list[list[Fraction]], width: int) -> int:
    pivots: dict[int, list[Fraction]] = {}
    for original in rows:
        row = original[:]
        for pivot in sorted(pivots):
            if row[pivot]:
                scale = row[pivot]
                row = [x - scale * y for x, y in zip(row, pivots[pivot])]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is not None:
            scale = row[pivot]
            pivots[pivot] = [x / scale for x in row]
    return len(pivots)


def main() -> None:
    assert not OUT.exists(), "versioned receipt already exists"
    paths = {key: P06 / name for key, name in NAMES.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert all(receipt["passed"] for receipt in data.values())
    target, independent = data["target"], data["target_independent"]
    assert [x["source_index"] for x in independent["channels"]] == [*range(10, 16), *range(26, 30), 34]
    for key, degree, count in (("n1", 1, 636), ("n3", 3, 24484)):
        producer, audit = data[key], data[key + "_independent"]
        assert producer["radical_degree"] == audit["radical_degree"] == degree
        assert producer["literal_rows"] == audit["literal_rows"] == [[0, x] for x in OUTPUTS]
        assert sum(item["raw_target_weight_columns"] for item in producer["entries"]) == count
        assert audit["complete_raw_target_weight_columns"] == count
        assert producer["complete_ambient_response_rank_on_six_rows"] == audit["six_row_response_rank"] == 0
        assert all(item["all_rows_zero"] for item in producer["entries"])
    controls = data["controls"]
    controls_audit = data["controls_independent"]
    assert controls_audit["passed"] and len(controls["controls"]) == 2
    assert all(any(Fraction(x) for x in row) for control in controls["controls"]
               for row in control["six_literal_row_values"] if any(Fraction(x) for x in row))
    assert data["allcharge_independent"]["passed"]

    branches = {}
    for sign in ("plus", "minus"):
        tb = target["branches"][sign]
        ib = independent["branches"][sign]
        rows = [[Fraction(x) for x in item["selected8_row"]]
                for item in tb["independent_witness_rows"]]
        assert [item["output_state"] for item in tb["independent_witness_rows"]] == OUTPUTS
        assert rows == [[Fraction(x) for x in item] for item in ib["exact_selected8_rows"]]
        assert rank(rows, 8) == tb["raw_target_rank_on_selected8_for_input0"] == 6
        residual = [[Fraction(x) for x in row] for row in
                    data["residual"]["branches"][sign]["selected8_coordinate_kernel_basis"]]
        assert len(residual) == 2 and all(len(row) == 8 for row in residual)
        assert rank(residual, 8) == 2
        assert all(sum(x * y for x, y in zip(row, vector)) == 0
                   for row in rows for vector in residual)
        assert data["residual"]["branches"][sign]["conditional_source_dimension_after_h4"] == 2
        assert data["selected8"]["branches"][sign]["selected_source_dimension_after_all_three_factors"] == 8
        witness = [[Fraction(x) for x in row] for row in
                   data["allcharge"]["branches"][sign]["exact_witness_matrix_integer_scaled"]]
        assert rank(witness, 8) == data["allcharge"]["branches"][sign]["all_charge_fhat_rank_on_selected8"] == 8
        restricted = [[sum(witness[i][j] * residual[k][j] for j in range(8))
                       for k in range(2)] for i in range(8)]
        assert rank(restricted, 2) == 2
        branches[sign] = {
            "selected_source_dimension_before_h4": 8,
            "six_correction_clean_literal_rows": [[0, x] for x in OUTPUTS],
            "exact_six_row_rank": 6,
            "necessary_source_dimension_after_h4": 2,
            "full_intrinsic_fhat_rank_on_remaining_two": 2,
            "remaining_selected8_basis": [[str(x) for x in row] for row in residual],
            "next_candidate_source_height": 6,
            "h6_candidate_coordinate_rank": data["residual"]["branches"][sign]["h6_candidate_coordinate_rank_on_residual2"],
        }
    result = {
        "schema": "p06-grade10-selected8-h4-six-row-necessary-binder-v1",
        "passed": True,
        "branches": branches,
        "ambient_h3_complete_raw_columns_per_row": 25120,
        "input_sha256": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                         for path in paths.values()},
        "scope": "Six exact all-output-charge h4 target rows annihilate the complete same-row ambient h3=N3+sN1 correction inventory, so any homogeneous grade10 strict regular-G4 common-parameter source satisfying these necessary equations lies in a two-dimensional selected-source subspace. Full intrinsic Fhat remains rank two there. This is not a complete selector solution or exclusion; h6 and later null equations remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
