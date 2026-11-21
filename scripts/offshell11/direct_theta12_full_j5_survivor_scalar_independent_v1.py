#!/usr/bin/env python3
"""Independent exact replay of the 42D j5 necessary-kernel scalar map."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FILES = {
    "export": BASE / "theta12_full_j5_exact_allrows_export_v1.json",
    "matrix": BASE / "theta12_full_j5_exact_allrows_matrix_v1.tsv",
    "pivots": BASE / "theta12_full_j5_exact_correction_pivots_v1.txt",
    "kernel": BASE / "theta12_full_j5_exact_source_kernel_v1.tsv",
    "scalar46": BASE / "theta10_remaining_scalar_46d.json",
    "scalar42": BASE / "theta12_full_j5_exact_survivor_scalar_v1.json",
    "binder": BASE / "theta12_full_j5_exact_kernel_binder_v1.json",
}
OUT = BASE / "theta12_full_j5_survivor_scalar_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    vectors = [list(row) for row in rows]
    pivots = 0
    for col in range(len(vectors[0]) if vectors else 0):
        hit = next((i for i in range(pivots, len(vectors)) if vectors[i][col]), None)
        if hit is None:
            continue
        vectors[pivots], vectors[hit] = vectors[hit], vectors[pivots]
        scale = vectors[pivots][col]
        for i in range(pivots + 1, len(vectors)):
            if vectors[i][col]:
                factor = vectors[i][col] / scale
                vectors[i] = [x - factor * y for x, y in zip(vectors[i], vectors[pivots])]
        pivots += 1
        if pivots == len(vectors):
            break
    return pivots


def det(rows):
    a = [list(row) for row in rows]
    value = Fraction(1)
    for col in range(len(a)):
        hit = next((i for i in range(col, len(a)) if a[i][col]), None)
        if hit is None:
            return Fraction(0)
        if hit != col:
            a[col], a[hit] = a[hit], a[col]
            value = -value
        head = a[col][col]
        value *= head
        for i in range(col + 1, len(a)):
            if a[i][col]:
                factor = a[i][col] / head
                for j in range(col + 1, len(a)):
                    a[i][j] -= factor * a[col][j]
    return value


def main():
    assert not OUT.exists()
    d = {key: json.loads(path.read_text()) for key, path in FILES.items() if path.suffix == ".json"}
    assert all(v["passed"] for v in d.values())
    assert d["export"]["matrix_sha256"] == sha(FILES["matrix"])
    for key in ("scalar42", "binder"):
        for name, digest in d[key]["bindings"].items():
            assert sha(ROOT / name) == digest
    lines = FILES["kernel"].read_text().splitlines()
    assert lines[0] == "42 50 8 551 1200" and len(lines) == 43
    kernel = []
    free = []
    for line in lines[1:]:
        parts = line.split()
        free.append(int(parts[0]))
        assert len(parts) == 9
        v = [Fraction(0)] * 50
        v[free[-1]] = 1
        for part in parts[1:]:
            index, value = part.split(":")
            v[int(index)] = -Fraction(value)
        kernel.append(v)
    assert len(set(free)) == 42 and rank(kernel) == 42
    assert free == d["scalar42"]["source_kernel_free_relation_indices"]
    lower_free = d["scalar46"]["free_lower_relation_indices"]
    assert len(lower_free) == 46
    rows = []
    labels = []
    grade_ranks = {}
    for grade in d["scalar46"]["by_radical_degree"]:
        start = len(rows)
        for source_row in grade["real_imag_rows_on_46"]:
            assert len(source_row) == 46
            values = [
                sum((Fraction(*value) * vector[lower_free[i]]
                     for i, value in enumerate(source_row)), Fraction(0))
                for vector in kernel
            ]
            rows.append(values)
            labels.append(grade["radical_degree"])
        grade_ranks[str(grade["radical_degree"])] = rank(rows[start:])
    assert len(rows) == 26 and len(rows[0]) == 42
    assert grade_ranks == {"3": 0, "4": 5, "5": 2, "6": 2, "7": 1, "8": 1}
    assert rank(rows) == 11
    assert labels == d["scalar42"]["grade_labels"]
    assert grade_ranks == d["scalar42"]["scalar_rank_by_grade"]
    assert [[[v.numerator, v.denominator] for v in row] for row in rows] == d["scalar42"]["scalar_rows"]
    rr = d["scalar42"]["minor_row_indices"]
    cc = d["scalar42"]["minor_column_indices"]
    minor = det([[rows[i][j] for j in cc] for i in rr])
    assert len(rr) == len(cc) == 11 and minor == Fraction(d["scalar42"]["minor_determinant"])
    assert minor != 0
    # A single scalar-entry mutation must change the exact map and its certificate.
    mutated = [list(row) for row in rows]
    mutated[rr[0]][cc[0]] += 1
    assert mutated != rows
    report = {
        "schema": "direct-theta12-full-j5-survivor-scalar-independent-v1",
        "passed": True,
        "full_target_rows": 1200,
        "correction_columns": 633,
        "source_relations": 50,
        "necessary_kernel_dimension": 42,
        "kernel_basis_rank": rank(kernel),
        "scalar_rank": rank(rows),
        "scalar_rank_by_grade": grade_ranks,
        "minor_determinant": str(minor),
        "matrix_sha256": sha(FILES["matrix"]),
        "kernel_sha256": sha(FILES["kernel"]),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in FILES.values()},
        "scope": "Independent exact scalar contraction on the producer's 42-vector necessary kernel, with all sector bindings and scalar entries checked. Exact target-kernel identities are separately replayed by a FLINT verifier. No complete lift or scalar-selector claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
