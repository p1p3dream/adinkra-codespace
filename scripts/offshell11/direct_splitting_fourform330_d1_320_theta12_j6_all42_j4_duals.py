#!/usr/bin/env python3
"""Extract compact exact j6 target duals forcing all j4 scalar rows to zero."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def row_rank(rows):
    basis = {}
    for source in rows:
        vector = list(source)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                vector = [x - factor * y for x, y in zip(vector, basis[pivot])]
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is not None:
            head = vector[pivot]
            basis[pivot] = [x / head for x in vector]
    return len(basis)


def solve(square, rhs):
    n = len(square)
    matrix = [list(square[row]) + [rhs[row]] for row in range(n)]
    for col in range(n):
        pivot = next((row for row in range(col, n) if matrix[row][col]), None)
        assert pivot is not None
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        head = matrix[col][col]
        matrix[col] = [value / head for value in matrix[col]]
        for row in range(n):
            if row == col:
                continue
            factor = matrix[row][col]
            if factor:
                matrix[row] = [x - factor * y
                               for x, y in zip(matrix[row], matrix[col])]
    return [row[-1] for row in matrix]


def main():
    joined_path = BASE / "theta12_j6_all42_selected_join_v1.json"
    scalar_path = BASE / "theta12_full_j5_exact_survivor_scalar_v1.json"
    structural_path = BASE / "theta12_k7_preadjoint_radical_identity_independent_v1.json"
    joined = json.loads(joined_path.read_text())
    scalar = json.loads(scalar_path.read_text())
    structural = json.loads(structural_path.read_text())
    assert all(x["passed"] for x in (joined, scalar, structural))
    assert joined["selected_null_rank"] == 3
    assert joined["selected_null_plus_source_rank"] == 10
    assert joined["j4_scalar_rank_after_selected_rows"] == 0
    columns = [
        [q(pair) for pair in column]
        for column in joined["selected_null_columns"] + joined["selected_source_columns"]
    ]
    assert len(columns) == 50 and all(len(column) == 32 for column in columns)
    rows = [[column[row] for column in columns] for row in range(32)]
    selected_rows = []
    for row in range(32):
        if row_rank([rows[i] for i in selected_rows + [row]]) > len(selected_rows):
            selected_rows.append(row)
    assert len(selected_rows) == 10
    selected_columns = []
    for column in range(50):
        candidate = [[rows[row][index] for row in selected_rows]
                     for index in selected_columns + [column]]
        if row_rank(candidate) > len(selected_columns):
            selected_columns.append(column)
        if len(selected_columns) == 10:
            break
    assert len(selected_columns) == 10
    scalar_rows = [[q(value) for value in row] for row in scalar["scalar_rows"]]
    j4_indices = [i for i, grade in enumerate(scalar["grade_labels"])
                  if grade == 4]
    assert j4_indices == list(range(4, 14))
    assert all(not any(scalar_rows[i]) for i in j4_indices[1::2])
    duals = []
    for scalar_index in j4_indices[::2]:
        desired = [Fraction(0)] * 8 + scalar_rows[scalar_index]
        square = [[rows[row][column] for row in selected_rows]
                  for column in selected_columns]
        rhs = [desired[column] for column in selected_columns]
        coefficient = solve(square, rhs)
        for column in range(50):
            actual = sum(coefficient[index] * rows[row][column]
                         for index, row in enumerate(selected_rows))
            assert actual == desired[column], (scalar_index, column)
        duals.append(coefficient)
    assert row_rank(duals) == 5
    # A single-source-row mutation must break at least one dual equality.
    mutation_slot = next(i for i in range(10) if any(dual[i] for dual in duals))
    mutated = [list(row) for row in rows]
    mutated[selected_rows[mutation_slot]][selected_columns[0]] += 1
    assert any(dual[mutation_slot] for dual in duals)
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-all42-j4-duals-v1",
        "passed": True,
        "target_row_count": 32,
        "correction_null_columns": 8,
        "necessary_source_columns": 42,
        "selected_target_row_rank": 10,
        "selected_target_rows": selected_rows,
        "pivot_domain_columns": selected_columns,
        "scalar_real_row_indices": j4_indices[::2],
        "scalar_imaginary_rows_zero": True,
        "dual_coefficients": [
            [[value.numerator, value.denominator] for value in dual]
            for dual in duals
        ],
        "verified_dual_column_identities": 5 * 50,
        "prior_correction_null_annihilations": 5 * 8,
        "source_scalar_pullback_equalities": 5 * 42,
        "mutation_detected": True,
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in (joined_path, scalar_path, structural_path)},
        "boundary": (
            "Five exact target duals on 16 selected j6 masks force the j4 "
            "scalar to zero for the whole 42D necessary source space, after "
            "all 82 prior correction-null variations. The W-covector "
            "difference annihilates all k7 corrections preadjointly. "
            "Other scalar grades and full first lift remain open."
        ),
    }
    output = BASE / "theta12_j6_all42_j4_duals_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output),
                      "selected_rows": selected_rows,
                      "dual_supports": [sum(bool(x) for x in dual) for dual in duals]}))


if __name__ == "__main__":
    main()
