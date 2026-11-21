#!/usr/bin/env python3
"""Exact old-source correction preserving 192 guards and repairing six invariant rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
SIX = BASE / "coupled_vector_320_t4_s3_sixrow_old_image_v1.json"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade5_frame_candidate_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_sixrow_old_repair_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at(column, row):
    return column.get(tuple(row[:3]), (0, 0))[row[3]]


def main():
    source, six, residual = [json.loads(path.read_text())
                             for path in (SOURCE, SIX, RESIDUAL)]
    assert all(x["passed"] for x in (source, six, residual))
    saved, bindings = images.read_columns(source)
    labels, columns = [], []
    for label, column in zip(source["column_labels"], saved):
        if label not in six["columns"]:
            continue
        joined = dict(column)
        for i, pair in enumerate(six["columns"][label]):
            if pair[0] or pair[1]:
                joined[-1, i, 0] = tuple(pair)
        labels.append(label)
        columns.append(joined)
    assert len(labels) == len(columns) == 248
    rhs = {(-1, i, 0): tuple(row[1:])
           for i, row in enumerate(residual["first_nonzero_invariant_rows"])}
    assert len(rhs) == 6
    modular = {}
    for prime in (65521, 65537):
        guard = rank.dense_rank(saved[:0] + [col for label, col in
                                zip(source["column_labels"], saved)
                                if label in six["columns"]], {}, prime)
        joined = rank.dense_rank(columns, rhs, prime)
        modular[str(prime)] = {"guard_rank": guard["joint_image_rank"],
                               "joint_image_rank": joined["joint_image_rank"],
                               "joint_augmented_rank": joined["with_grade4_residual"]}
        assert modular[str(prime)] == {"guard_rank": 109,
                                       "joint_image_rank": 110,
                                       "joint_augmented_rank": 110}
    selected = rank.dense_rank(columns, rhs, 65521)["independent_indices"]
    rows = rank.dense_rank(columns, rhs, 65521)["minor_rows"]
    assert len(selected) == len(rows) == 110
    chosen = [columns[j] for j in selected]
    matrix = [[at(column, row) for column in chosen] for row in rows]
    coefficients = exact.solve(matrix, [-at(rhs, row) for row in rows])
    checked = set(rhs)
    for column in columns:
        checked.update(column)
    nonzero = []
    for key in sorted(checked):
        for part in (0, 1):
            value = Fraction(rhs.get(key, (0, 0))[part])
            value += sum(coeff * col.get(key, (0, 0))[part]
                         for coeff, col in zip(coefficients, chosen))
            if value:
                nonzero.append([*key, part, value.numerator, value.denominator])
    assert not nonzero, nonzero[:4]
    terms = [{"label": labels[index],
              "integer_source_scaled_image_coefficient": [value.numerator, value.denominator],
              "relative_original_defect_image_coefficient": [
                  (value / residual["integer_multiplier_of_original_defect"]).numerator,
                  (value / residual["integer_multiplier_of_original_defect"]).denominator]}
             for index, value in zip(selected, coefficients) if value]
    result = {
        "schema": "coupled-vector-320-t4-s3-sixrow-old-repair-v1",
        "passed": True,
        "modular_ranks": modular,
        "old_source_channels": len(labels),
        "selected_independent_columns": len(selected),
        "exact_repair_terms": terms,
        "exact_zero_on_192_guards_and_six_invariant_rows": True,
        "complex_components_checked": len(checked) * 2,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings | {SOURCE, SIX, RESIDUAL,
                                                 Path(__file__), Path(images.__file__),
                                                 Path(rank.__file__), Path(exact.__file__)}},
        "boundary": "Exact repair of the current candidate on the 192 archived guard keys and six newly failed invariant rows using old k5/k6 channels. Other invariant rows, full grade-four/five targets, higher grades, source constraints and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(terms), len(checked))


if __name__ == "__main__":
    main()
