#!/usr/bin/env python3
"""Construct a characteristic-zero dual excluding the recorded 275 channels."""

import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as linear
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SCREEN = BASE / "coupled_vector_320_t4_s3_grade4_full275_guard_joint_v1.json"
VECTOR_SCALAR = BASE / "coupled_vector_320_t4_s3_vector_scalar_frame_image_v1.json"
GUARD4_SCALAR = BASE / "coupled_vector_320_t4_s2_grade4_holdout_scalar_k5_v2.json"
GUARD5_SCALAR = BASE / "coupled_vector_320_t4_s2_fresh_grade5_vector_k5_scalar_v1.json"
FAMILY = BASE / "coupled_vector_320_t4_s2_joint_grade45_full_family_audit_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_full275_exact_separator_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at(column, row):
    return column.get(tuple(row[:3]), (0, 0))[row[3]]


def main():
    report = json.loads(SCREEN.read_text())
    assert report["passed"] and report["source_columns"] == 275
    vector_scalar, guard4_scalar, guard5_scalar, family = [
        json.loads(path.read_text()) for path in
        (VECTOR_SCALAR, GUARD4_SCALAR, GUARD5_SCALAR, FAMILY)]
    assert all(d["passed"] for d in
               (vector_scalar, guard4_scalar, guard5_scalar, family))
    assert family["physical_k5_k6_channels"] == 285
    assert family["separately_zero_vector_k5_scalar_channels"] == 10
    assert guard4_scalar["nonzero_columns"] == guard5_scalar["nonzero_columns"] == 0
    assert guard4_scalar["target_keys"] == guard5_scalar["target_keys"] == 96
    assert len(vector_scalar["columns"]) == 10
    assert all(column["row_values"][i] == [0, 0]
               for column in vector_scalar["columns"] for i in range(100, 136))
    assert all((item["joint_image_rank"], item["with_grade4_residual"]) == (119, 120)
               for item in report["ranks"].values())
    payload = ROOT / report["payload"]
    assert sha(payload) == report["payload_sha256"]
    with gzip.open(payload, "rt") as handle:
        data = json.load(handle)
    columns = [{tuple(row[:3]): tuple(row[3:]) for row in items}
               for items in data["columns"]]
    residual = {tuple(row[:3]): tuple(row[3:])
                for row in data["residual"]}
    assert len(columns) == 275 and len(residual) == 36
    image = linear.dense_rank(columns, {}, 65521)
    assert image["joint_image_rank"] == 119
    selected = image["independent_indices"]
    base_rows = image["minor_rows"]
    augmented_rows = report["ranks"]["65521"]["minor_rows"]
    extra = set(map(tuple, augmented_rows)) - set(map(tuple, base_rows))
    assert len(selected) == len(base_rows) == 119 and len(extra) == 1
    extra = list(extra)[0]
    matrix = [[at(columns[j], row) for row in base_rows] for j in selected]
    rhs = [-at(columns[j], extra) for j in selected]
    print("SOLVE", len(matrix), len(matrix[0]), flush=True)
    coefficients = exact.solve(matrix, rhs)
    dual = [(tuple(row), value) for row, value in zip(base_rows, coefficients)
            if value]
    dual.append((extra, Fraction(1)))
    assert len(dual) <= 120
    print("VERIFY", len(dual), len(columns), flush=True)
    nonzero_columns = []
    for index, column in enumerate(columns):
        total = sum(value * at(column, row) for row, value in dual)
        if total:
            nonzero_columns.append([index, data["column_labels"][index],
                                    total.numerator, total.denominator])
    assert not nonzero_columns, nonzero_columns[:3]
    residual_value = sum(value * at(residual, row) for row, value in dual)
    assert residual_value
    result = {
        "schema": "coupled-vector-320-t4-s3-grade4-full275-exact-separator-v1",
        "passed": True,
        "annihilated_source_columns": len(columns),
        "additional_zero_vector_scalar_columns": 10,
        "selected_basis_columns": selected,
        "dual_support": [[*row, value.numerator, value.denominator]
                         for row, value in dual],
        "dual_support_size": len(dual),
        "dual_residual_value": [residual_value.numerator,
                                residual_value.denominator],
        "all_column_pairings_zero": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SCREEN, payload, VECTOR_SCALAR,
                                      GUARD4_SCALAR, GUARD5_SCALAR, FAMILY,
                                      Path(__file__))},
        "boundary": "Characteristic-zero separator for the complete recorded 275 k5/k6 image columns on the 192 selected guard keys and 36 new invariant grade-four rows. The ten omitted vector-k5 scalar channels have certified zero image on all these rows. This excludes correction within that fixed channel inventory while preserving the guards, not grade-three-preserving k4 changes, changed lower representatives, or all conceivable parents.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(dual),
          result["dual_residual_value"])


if __name__ == "__main__":
    main()
