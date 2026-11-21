#!/usr/bin/env python3
"""Exact theta-six invariant correction to all three transverse coefficients."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
TARGET = BASE / "coupled_vector_320_theta6_target_matrix_v1.json"
DEFECT = BASE / "coupled_vector_320_regular_second_defect_lowtype_v1.json"
COKERNEL = BASE / "coupled_vector_320_theta6_cokernel_covector_v1.json"
OUT = BASE / "coupled_vector_320_regular_second_lift_exact_v1.json"
PRIME = 65521


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def div_exact(a, b):
    denominator = b[0] * b[0] + b[1] * b[1]
    numerator_re = a[0] * b[0] + a[1] * b[1]
    numerator_im = a[1] * b[0] - a[0] * b[1]
    assert denominator and numerator_re % denominator == 0
    assert numerator_im % denominator == 0
    return numerator_re // denominator, numerator_im // denominator


def modular_columns(columns):
    root = next(x for x in range(PRIME)
                if x * x % PRIME == PRIME - 1)
    pivots = {}
    selected = []
    for index, column in enumerate(columns):
        v = [(a + root * b) % PRIME for a, b in column]
        for lead, basis in sorted(pivots.items()):
            factor = v[lead]
            if factor:
                v = [(a - factor * b) % PRIME
                     for a, b in zip(v, basis)]
        lead = next((i for i, value in enumerate(v) if value), None)
        if lead is not None:
            scale = pow(v[lead], -1, PRIME)
            pivots[lead] = [value * scale % PRIME for value in v]
            selected.append(index)
    assert len(selected) == len(pivots) == 87
    return selected, root


def bareiss(matrix):
    rows = [list(row) for row in matrix]
    n = len(rows)
    variables = len(rows[0]) - 3
    assert n == 88 and variables == 87
    previous = (1, 0)
    row_swaps = 0
    largest_bits = 0
    for k in range(variables):
        pivot_row = next((i for i in range(k, n)
                          if rows[i][k] != (0, 0)), None)
        assert pivot_row is not None, k
        if pivot_row != k:
            rows[k], rows[pivot_row] = rows[pivot_row], rows[k]
            row_swaps += 1
        pivot = rows[k][k]
        for i in range(k + 1, n):
            factor = rows[i][k]
            for j in range(k + 1, variables + 3):
                numerator = sub(mul(pivot, rows[i][j]),
                                mul(factor, rows[k][j]))
                rows[i][j] = div_exact(numerator, previous)
                largest_bits = max(largest_bits,
                                   rows[i][j][0].bit_length(),
                                   rows[i][j][1].bit_length())
            rows[i][k] = (0, 0)
        previous = pivot
    assert all(value == (0, 0) for value in rows[-1])
    return rows, row_swaps, largest_bits


def qadd(a, b):
    return a[0] + b[0], a[1] + b[1]


def qsub(a, b):
    return a[0] - b[0], a[1] - b[1]


def qmul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def qdiv(a, b):
    numerator = qmul(a, (b[0], -b[1]))
    denominator = b[0] * b[0] + b[1] * b[1]
    assert denominator
    return numerator[0] / denominator, numerator[1] / denominator


def solve(rows, selected):
    result = []
    zero = Fraction(0)
    for power in range(3):
        solution = [(zero, zero) for _ in range(87)]
        for k in range(86, -1, -1):
            rhs = (Fraction(rows[k][87 + power][0]),
                   Fraction(rows[k][87 + power][1]))
            for j in range(k + 1, 87):
                rhs = qsub(rhs, qmul(rows[k][j], solution[j]))
            solution[k] = qdiv(rhs, rows[k][k])
        result.append(solution)
    return result


def main():
    assert not OUT.exists()
    target, defect, cokernel = [json.loads(path.read_text())
                               for path in (TARGET, DEFECT, COKERNEL)]
    assert all(x["passed"] for x in (target, defect, cokernel))
    assert defect["primitive_cokernel_response_by_s_power"] == [
        [0, 0], [0, 0], [0, 0]]
    columns = [[tuple(pair) for pair in col]
               for col in target["matrix_columns"]]
    target_rows = [[tuple(row[power]) for power in range(3)]
                   for row in defect["rows_gaussian_integer_scale_5760"]]
    assert len(columns) == 119 and all(len(col) == 88 for col in columns)
    assert len(target_rows) == 88
    selected, root = modular_columns(columns)
    matrix = [[columns[index][row] for index in selected] +
              [tuple(-x for x in target_rows[row][power])
               for power in range(3)]
              for row in range(88)]
    triangular, swaps, bits = bareiss(matrix)
    solutions = solve(triangular, selected)
    exact_checks = 0
    serialized = []
    for power, solution in enumerate(solutions):
        entries = []
        for source_index, value in zip(selected, solution):
            if value != (0, 0):
                entries.append([source_index,
                                value[0].numerator, value[0].denominator,
                                value[1].numerator, value[1].denominator])
        serialized.append(entries)
        for row in range(88):
            actual = (Fraction(target_rows[row][power][0]),
                      Fraction(target_rows[row][power][1]))
            for source_index, value in zip(selected, solution):
                actual = qadd(actual,
                              qmul(columns[source_index][row], value))
            assert actual == (0, 0), (power, row, actual)
            exact_checks += 1
    result = {
        "schema": "coupled-vector-320-regular-second-lift-exact-v1",
        "passed": True,
        "momentum": "p=t(v1+s*w1)",
        "source_scale": 5760,
        "correction_equation": "P320 partial U6_k = -P320 D1 U4_k for k=0,1,2",
        "invariant_target_dimension": 88,
        "ordinary_derivative_source_channels": 119,
        "exact_image_rank": 87,
        "modular_pivot_prime": PRIME,
        "modular_i_root": root,
        "selected_source_columns": selected,
        "bareiss_row_swaps": swaps,
        "max_intermediate_integer_bits": bits,
        "correction_coefficients_by_s_power": serialized,
        "full_invariant_target_exact_checks": exact_checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TARGET, DEFECT, COKERNEL,
                                      Path(__file__))},
        "boundary": "Exact invariant theta-six second-order correction coefficients for the specified first lift. Exporting full regular theta-six source columns, full-target replay, higher recurrence, Fhat image and physical head remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "nonzero_coefficients":
                      [len(x) for x in serialized], "checks": exact_checks,
                      "max_bits": bits}))


if __name__ == "__main__":
    main()
