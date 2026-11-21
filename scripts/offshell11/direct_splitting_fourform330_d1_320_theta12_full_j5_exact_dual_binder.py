#!/usr/bin/env python3
"""Verify two exact full-j5 target dual identities from sparse rationals."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOLVER = ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_full_j5_exact_dual_flint.cpp"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def fraction(text):
    return Fraction(text)


def main():
    modular_path = BASE / "theta12_full_j5_mod_gate_v3.json"
    export_path = BASE / "theta12_full_j5_exact_pivot_export_v3.json"
    matrix_path = BASE / "theta12_full_j5_exact_pivot_matrix_v3.tsv"
    rhs_path = BASE / "theta12_full_j5_exact_pivot_rhs_v3.tsv"
    dual_path = BASE / "theta12_full_j5_exact_duals_local_v3.tsv"
    modular = json.loads(modular_path.read_text())
    export = json.loads(export_path.read_text())
    assert modular["passed"] and export["passed"]
    assert export["bindings"][modular_path.name] == digest(modular_path)
    assert export["matrix_sha256"] == digest(matrix_path)
    assert export["rhs_sha256"] == digest(rhs_path)
    assert modular["correction_columns"] == 633
    assert modular["lower_compatible_source_columns"] == 50
    assert modular["target_real_rows"] == 1200

    with matrix_path.open() as stream:
        rows, columns, count = map(int, stream.readline().split())
        assert (rows, columns) == (559, 683)
        entries = []
        for line in stream:
            row, column, numerator, denominator = map(int, line.split())
            assert 0 <= row < rows and 0 <= column < columns
            entries.append((row, column, Fraction(numerator, denominator)))
        assert len(entries) == count == export["nonzero_entries"]

    rhs = []
    pivot_columns = []
    with rhs_path.open() as stream:
        n_columns, n_pivots, n_right = map(int, stream.readline().split())
        assert (n_columns, n_pivots, n_right) == (683, 559, 2)
        for line in stream:
            column, pivot, n0, d0, n1, d1 = map(int, line.split())
            assert column == len(rhs) and pivot in (0, 1)
            if pivot:
                pivot_columns.append(column)
            rhs.append((Fraction(n0, d0), Fraction(n1, d1)))
    assert pivot_columns == export["pivot_columns"]
    assert export["target_rows"] == modular["pivot_target_rows"]["output"]

    duals = [[], []]
    with dual_path.open() as stream:
        n_rows, n_duals, n_columns, n_entries = map(int, stream.readline().split())
        assert (n_rows, n_duals, n_columns, n_entries) == (559, 2, 683, count)
        for line in stream:
            row, value0, value1 = line.split()
            assert int(row) == len(duals[0])
            duals[0].append(fraction(value0))
            duals[1].append(fraction(value1))
    assert all(len(dual) == rows for dual in duals)

    responses = [[Fraction(0) for _ in range(columns)] for _ in range(2)]
    mutation = None
    for row, column, value in entries:
        for index, dual in enumerate(duals):
            coefficient = dual[row]
            if coefficient:
                responses[index][column] += coefficient * value
                if mutation is None:
                    mutation = {"local_target_row": row,
                                "physical_target_row": export["target_rows"][row],
                                "source_column": column,
                                "matrix_entry_plus_one_residual": [
                                    [item[row].numerator, item[row].denominator]
                                    for item in duals]}
    assert mutation and any(item[0] for item in mutation["matrix_entry_plus_one_residual"])
    for index in range(2):
        assert responses[index] == [value[index] for value in rhs]
    assert all(rhs[column] == (0, 0) for column in range(633))
    assert all(row[1] == [0, 1] and row[3] == [0, 1]
               for row in export["scalar_on_50"])
    assert all(rhs[633 + column] == (
        Fraction(export["scalar_on_50"][column][0][0],
                 export["scalar_on_50"][column][0][1]),
        Fraction(export["scalar_on_50"][column][2][0],
                 export["scalar_on_50"][column][2][1]))
        for column in range(50))

    minor = None
    for first in range(50):
        for second in range(first + 1, 50):
            a, b = rhs[633 + first]
            c, d = rhs[633 + second]
            determinant = a * d - b * c
            if determinant:
                minor = {"relation_columns": [first, second],
                         "determinant": [determinant.numerator,
                                         determinant.denominator]}
                break
        if minor:
            break
    assert minor
    supports = []
    for dual in duals:
        supports.append([[export["target_rows"][row],
                          [value.numerator, value.denominator]]
                         for row, value in enumerate(dual) if value])

    report = {
        "schema": "direct-splitting-fourform330-theta12-full-j5-exact-dual-binder-v3",
        "passed": True,
        "correction_columns_annihilated": 633,
        "lower_compatible_source_columns_pulled_back": 50,
        "target_real_rows": 1200,
        "exact_pivot_square_size": 559,
        "modular_pivot_square_rank_lower_bound": 559,
        "dual_supports": [len(support) for support in supports],
        "dual_target_rows_and_coefficients": supports,
        "source_scalar_rank_two_minor": minor,
        "imaginary_scalar_rows_zero_on_all_50": True,
        "exact_dual_response_checks": 2 * 683,
        "matrix_entry_plus_one_mutation": mutation,
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in
                     (modular_path, export_path, matrix_path, rhs_path,
                      dual_path, SOLVER)},
        "proof": "The two rational target-side duals annihilate all 633 correction columns and pull back exactly to both independent j3 scalar coordinates on all 50 lower-compatible leading relations. The remaining imaginary scalar rows vanish. Any exact first-lift solution in this invariant j0..5 necessary category has zero j3 scalar head.",
        "boundary": "Necessary regular first-lift equations for strict fourform330 with P320 projected first derivative at fixed null frame. Other scalar grades, higher leading grades, nonregular or pole corrections, C_sigma, Fhat, physical quotient and off-shell closure remain open. Independent assembly audit is pending.",
    }
    out = BASE / "theta12_full_j5_exact_dual_binder_v3.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "supports": report["dual_supports"],
                      "minor": minor}))


if __name__ == "__main__":
    main()
