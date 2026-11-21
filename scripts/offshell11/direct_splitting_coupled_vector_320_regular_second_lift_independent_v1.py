#!/usr/bin/env python3
"""Independent modular-rank and rational-residual audit of second lift."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
TARGET = BASE / "coupled_vector_320_theta6_target_matrix_v1.json"
DEFECT = BASE / "coupled_vector_320_regular_second_defect_lowtype_v1.json"
SOLUTION = BASE / "coupled_vector_320_regular_second_lift_exact_v1.json"
COKERNEL = BASE / "coupled_vector_320_theta6_cokernel_covector_v1.json"
OUT = BASE / "coupled_vector_320_regular_second_lift_independent_v1.json"
PRIME = 1000003


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(a, b):
    return ((a[0] * b[0] - a[1] * b[1]) % PRIME,
            (a[0] * b[1] + a[1] * b[0]) % PRIME)


def inverse(a):
    norm = (a[0] * a[0] + a[1] * a[1]) % PRIME
    assert norm
    scale = pow(norm, -1, PRIME)
    return (a[0] * scale % PRIME, -a[1] * scale % PRIME)


def rank_selected(columns, selected):
    rows = [[tuple(value % PRIME for value in columns[index][row])
             for index in selected] for row in range(88)]
    rank = 0
    for col in range(len(selected)):
        pivot = next((r for r in range(rank, 88)
                      if rows[r][col] != (0, 0)), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = inverse(rows[rank][col])
        rows[rank] = [mul(value, inv) for value in rows[rank]]
        for r in range(rank + 1, 88):
            factor = rows[r][col]
            if factor != (0, 0):
                rows[r] = [((a[0] - b[0]) % PRIME,
                            (a[1] - b[1]) % PRIME)
                           for a, b in zip(rows[r],
                                           (mul(factor, value)
                                            for value in rows[rank]))]
        rank += 1
    return rank


def main():
    assert not OUT.exists()
    target, defect, solution, cokernel = [json.loads(path.read_text())
                                          for path in (TARGET, DEFECT,
                                                       SOLUTION, COKERNEL)]
    assert all(value["passed"] for value in
               (target, defect, solution, cokernel))
    columns = target["matrix_columns"]
    selected = solution["selected_source_columns"]
    assert len(columns) == 119 and len(selected) == 87
    rank = rank_selected(columns, selected)
    assert rank == 87
    weights = cokernel["primitive_covector"]
    assert len(weights) == 88
    left_checks = 0
    for column in columns:
        assert sum(weight * row[0] for weight, row in zip(weights, column)) == 0
        assert sum(weight * row[1] for weight, row in zip(weights, column)) == 0
        left_checks += 1
    rows = defect["rows_gaussian_integer_scale_5760"]
    solutions = solution["correction_coefficients_by_s_power"]
    checks = 0
    first_nonzero = None
    for power, entries in enumerate(solutions):
        for row in range(88):
            re = Fraction(rows[row][power][0])
            im = Fraction(rows[row][power][1])
            for index, rnum, rden, inum, iden in entries:
                a, b = columns[index][row]
                x, y = Fraction(rnum, rden), Fraction(inum, iden)
                re += a * x - b * y
                im += a * y + b * x
            assert re == 0 and im == 0
            checks += 1
        if first_nonzero is None and entries:
            first_nonzero = (power, entries[0])
    assert checks == 264 and first_nonzero is not None
    power, entry = first_nonzero
    source_index = entry[0]
    witness_row = next(row for row in range(88)
                       if columns[source_index][row] != [0, 0])
    # Perturbing one solution coefficient by one changes this row.
    assert columns[source_index][witness_row] != [0, 0]
    report = {
        "schema": "coupled-vector-320-regular-second-lift-independent-v1",
        "passed": True,
        "modular_field": "F_1000003[i], i^2=-1",
        "selected_column_rank": rank,
        "exact_left_kernel_column_checks": left_checks,
        "exact_correction_row_checks": checks,
        "one_coefficient_mutation_witness": [power, source_index,
                                             witness_row],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TARGET, DEFECT, SOLUTION,
                                      COKERNEL, Path(__file__))},
        "boundary": "Independent arithmetic audit of the saved invariant target matrix and coefficients. Full-target promotion still uses the written Spin9 equivariance and coordinate-frame injectivity argument.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "rank": rank,
                      "checks": checks}))


if __name__ == "__main__":
    main()
