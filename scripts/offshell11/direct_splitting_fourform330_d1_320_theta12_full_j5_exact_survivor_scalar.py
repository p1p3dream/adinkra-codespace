#!/usr/bin/env python3
"""Exact scalar map on the fully verified j0..5 necessary source kernel."""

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


def rank(rows):
    basis = {}
    for source in rows:
        vector = list(source)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                vector = [x - factor * y for x, y in zip(vector, basis[pivot])]
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is not None:
            scale = vector[pivot]
            basis[pivot] = [x / scale for x in vector]
    return len(basis)


def determinant(rows):
    matrix = [list(row) for row in rows]
    n = len(matrix)
    value = Fraction(1)
    for col in range(n):
        pivot = next((row for row in range(col, n) if matrix[row][col]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != col:
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            value = -value
        head = matrix[col][col]
        value *= head
        for row in range(col + 1, n):
            scale = matrix[row][col] / head
            if scale:
                for other in range(col, n):
                    matrix[row][other] -= scale * matrix[col][other]
    return value


def main():
    kernel_path = BASE / "theta12_full_j5_exact_source_kernel_v1.tsv"
    export_path = BASE / "theta12_full_j5_exact_allrows_export_v1.json"
    scalar_path = BASE / "theta10_remaining_scalar_46d.json"
    correction_pivots = BASE / "theta12_full_j5_exact_correction_pivots_v1.txt"
    matrix_path = BASE / "theta12_full_j5_exact_allrows_matrix_v1.tsv"
    export = json.loads(export_path.read_text())
    scalar = json.loads(scalar_path.read_text())
    assert export["passed"] and scalar["passed"]
    assert export["matrix_sha256"] == digest(matrix_path)
    lines = kernel_path.read_text().splitlines()
    assert lines[0] == "42 50 8 551 1200" and len(lines) == 43
    kernel = []
    free_indices = []
    for line in lines[1:]:
        parts = line.split()
        free = int(parts[0])
        assert free not in free_indices
        free_indices.append(free)
        vector = [Fraction(0) for _ in range(50)]
        vector[free] = 1
        assert len(parts) == 9
        for part in parts[1:]:
            pivot_text, value_text = part.split(":")
            pivot = int(pivot_text)
            vector[pivot] = -Fraction(value_text)
        kernel.append(vector)
    assert rank(kernel) == 42
    lower_free = scalar["free_lower_relation_indices"]
    assert len(lower_free) == 46
    scalar_rows = []
    grade_counts = {}
    grade_labels = []
    for grade in scalar["by_radical_degree"]:
        grade_start = len(scalar_rows)
        j = grade["radical_degree"]
        for row in grade["real_imag_rows_on_46"]:
            assert len(row) == 46
            mapped = [
                sum(q(value) * source[lower_free[index]]
                    for index, value in enumerate(row))
                for source in kernel
            ]
            scalar_rows.append(mapped)
            grade_labels.append(j)
        grade_counts[str(j)] = rank(scalar_rows[grade_start:])
    total = rank(scalar_rows)
    assert grade_counts["3"] == 0
    assert total == 11

    # Choose a full-rank minor by exact greedy row/column elimination.
    chosen_rows = []
    for i in range(len(scalar_rows)):
        if rank([scalar_rows[j] for j in chosen_rows + [i]]) > len(chosen_rows):
            chosen_rows.append(i)
    assert len(chosen_rows) == total
    chosen_columns = []
    for i in range(42):
        columns_as_rows = [
            [scalar_rows[row][col] for row in chosen_rows]
            for col in chosen_columns + [i]
        ]
        if rank(columns_as_rows) > len(chosen_columns):
            chosen_columns.append(i)
        if len(chosen_columns) == total:
            break
    assert len(chosen_columns) == total
    minor = determinant([
        [scalar_rows[row][col] for col in chosen_columns]
        for row in chosen_rows
    ])
    assert minor != 0
    report = {
        "schema": "direct-splitting-fourform330-theta12-full-j5-exact-survivor-scalar-v1",
        "passed": True,
        "necessary_source_kernel_dimension": 42,
        "scalar_rank": total,
        "scalar_rank_by_grade": grade_counts,
        "scalar_rows": [
            [[value.numerator, value.denominator] for value in row]
            for row in scalar_rows
        ],
        "grade_labels": grade_labels,
        "source_kernel_free_relation_indices": free_indices,
        "minor_row_indices": chosen_rows,
        "minor_column_indices": chosen_columns,
        "minor_determinant": str(minor),
        "bindings": {
            str(path.relative_to(ROOT)): digest(path)
            for path in (kernel_path, export_path, scalar_path,
                         correction_pivots, matrix_path)
        },
        "boundary": (
            "Exact scalar rank on the 42-dimensional necessary j0..5 first-lift "
            "source kernel only. A nonzero scalar here does not establish a "
            "complete first lift through later j grades, a generic-null source, "
            "C_sigma, Fhat, physical quotient or closure."
        ),
    }
    out = BASE / "theta12_full_j5_exact_survivor_scalar_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "kernel": 42,
                      "scalar_rank": total, "by_grade": grade_counts,
                      "minor_rows": chosen_rows,
                      "minor_columns": chosen_columns}))


if __name__ == "__main__":
    main()
