#!/usr/bin/env python3
"""Independent row-oriented exact replay of the corrected j5 dual certificate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
BINDER = BASE / "theta12_full_j5_exact_dual_binder_v3.json"
EXPORT = BASE / "theta12_full_j5_exact_pivot_export_v3.json"
OUT = BASE / "theta12_full_j5_exact_dual_independent_v1.json"
MATRIX = BASE / "theta12_full_j5_exact_pivot_matrix_independent_v1.tsv"
RHS = BASE / "theta12_full_j5_exact_pivot_rhs_independent_v1.tsv"
BRANCHES = (("36", "36", 34, 24, 34), ("84", "84p", 51, 34, 47),
            ("84", "84n", 51, 34, 47), ("126", "126", 65, 38, 55))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(value[0], value[1])


def main():
    assert not any(path.exists() for path in (OUT, MATRIX, RHS))
    binder, export = [json.loads(path.read_text()) for path in (BINDER, EXPORT)]
    assert binder["passed"] and export["passed"]
    for name, digest in export["bindings"].items():
        assert sha(BASE / name) == digest
    for name, digest in binder["bindings"].items():
        assert sha(ROOT / name) == digest
    cache = {}
    def get(name):
        if name not in cache:
            item = json.loads((BASE / name).read_text())
            assert item["passed"], name
            cache[name] = item
        return cache[name]
    lower = get("theta12_necessary_j012_rank.json")
    rel = get("theta10_j0123_lift_relation_basis.json")
    low_index = {tuple(label): i for i, label in enumerate(lower["source_labels"])}
    correction_labels = [tuple(label) for label in rel["correction_labels"]]
    source_labels = [tuple(label) for label in rel["source_labels"]]
    assert len(low_index) == 120 and len(correction_labels) == 249 and len(source_labels) == 650
    all_labels = list(correction_labels)
    for typ, branch, _, _, count in BRANCHES:
        all_labels.extend((5, typ, branch, copy) for copy in range(count))
    for typ, branch, count, _, _ in BRANCHES:
        all_labels.extend((6, typ, branch, copy) for copy in range(count))
    assert len(all_labels) == 633 and len(set(all_labels)) == 633
    rows = export["target_rows"]
    assert len(rows) == 559 and rows == sorted(set(rows))
    pivots = export["pivot_columns"]
    assert len(pivots) == 559 and len(set(pivots)) == 559

    def sector_value(prefix, k, branch, j, target, copy, component):
        key = "projected_d0_values_rational_pairs" if prefix == "theta12_adjoint" else "projected_momentum_values_rational_pairs"
        values = get(f"{prefix}_k{k}_{branch}_j{j}_{target}.json")[key][copy]
        return q(values[component // 2][component & 1])

    def correction_value(label, row):
        k, typ, branch, copy = label
        if row < 160:
            return q(lower["matrix_rows"][row][low_index[label]]) if k <= 3 else Fraction(0)
        if row < 392:
            if k not in (3, 4):
                return Fraction(0)
            target, offset = ("16", 160) if row < 256 else ("128", 256)
            return sector_value("theta12_adjoint", k, branch, 3, target, copy, row - offset)
        if row < 748:
            if k not in (4, 5):
                return Fraction(0)
            target, offset = ("16", 392) if row < 536 else ("128", 536)
            return sector_value("theta12_adjoint", k, branch, 4, target, copy, row - offset)
        if k not in (5, 6):
            return Fraction(0)
        target, offset = ("16", 748) if row < 940 else ("128", 940)
        return sector_value("theta12_adjoint", k, branch, 5, target, copy, row - offset)

    def source_value(relation, row):
        if row < 392:
            return Fraction(0)
        total = Fraction(0)
        for index, coefficient in relation:
            weight = q(coefficient)
            if index < 249:
                k, typ, branch, copy = correction_labels[index]
                if k == 4 and row < 748:
                    total += weight * correction_value(correction_labels[index], row)
                continue
            for source, kernel_weight in rel["p0_kernel_vectors"][index - 249]:
                k, typ, branch, copy = source_labels[source]
                if (k == 4 and 392 <= row < 748) or (k == 5 and row >= 748):
                    target, offset, degree = (
                        (("16", 392, 4) if row < 536 else ("128", 536, 4))
                        if row < 748 else
                        (("16", 748, 5) if row < 940 else ("128", 940, 5)))
                    total += weight * q(kernel_weight) * sector_value(
                        "theta10_momentum_pullback", k, branch, degree,
                        target, copy, row - offset)
        return total

    def scalar_values(relation):
        result = [Fraction(0)] * 4
        for index, coefficient in relation:
            if index < 249:
                continue
            weight = q(coefficient)
            for source, kernel_weight in rel["p0_kernel_vectors"][index - 249]:
                k, typ, branch, copy = source_labels[source]
                if k not in (3, 4, 5):
                    continue
                values = get(f"theta10_scalar_all_j3_k{k}_{branch}.json")[
                    "scalar_coordinate_values_rational_pairs"][copy]
                for coordinate in range(2):
                    for component in range(2):
                        result[2 * coordinate + component] += (
                            weight * q(kernel_weight) * q(values[coordinate][component]))
        return result

    relations = rel["fifty_joint_relations"]
    assert len(relations) == 50
    scalar = [scalar_values(relation) for relation in relations]
    assert all(values[1] == values[3] == 0 for values in scalar)
    matrix_rows = []
    for row in rows:
        values = [correction_value(label, row) for label in all_labels]
        values.extend(source_value(relation, row) for relation in relations)
        assert len(values) == 683
        matrix_rows.append(values)
    entries = [(local, col, value) for local, values in enumerate(matrix_rows)
               for col, value in enumerate(values) if value]
    entries.sort(key=lambda item: (item[1], item[0]))
    with MATRIX.open("w") as stream:
        stream.write(f"559 683 {len(entries)}\n")
        for local, col, value in entries:
            stream.write(f"{local} {col} {value.numerator} {value.denominator}\n")
    assert sha(MATRIX) == export["matrix_sha256"]
    with RHS.open("w") as stream:
        stream.write("683 559 2\n")
        for col in range(683):
            values = [Fraction(0)] * 4 if col < 633 else scalar[col - 633]
            stream.write(f"{col} {int(col in pivots)} "
                         f"{values[0].numerator} {values[0].denominator} "
                         f"{values[2].numerator} {values[2].denominator}\n")
    assert sha(RHS) == export["rhs_sha256"]
    row_index = {row: local for local, row in enumerate(rows)}
    assert all(row in row_index for dual in binder["dual_target_rows_and_coefficients"]
               for row, _ in dual)
    dual_responses = []
    for dual_no, dual in enumerate(binder["dual_target_rows_and_coefficients"]):
        assert len(dual) == 199
        response = [Fraction(0)] * 683
        for row, coefficient in dual:
            data = matrix_rows[row_index[row]]
            factor = q(coefficient)
            for col, value in enumerate(data):
                if value:
                    response[col] += factor * value
        assert all(value == 0 for value in response[:633])
        assert all(response[633 + col] == scalar[col][2 * dual_no] for col in range(50))
        dual_responses.append(response)
    determinant = (scalar[10][0] * scalar[11][2] -
                   scalar[11][0] * scalar[10][2])
    assert determinant == q(binder["source_scalar_rank_two_minor"]["determinant"])
    mutation = binder["matrix_entry_plus_one_mutation"]
    row = mutation["physical_target_row"]
    assert mutation["source_column"] == 3 and row == 4
    assert [[*coeff] for coeff in mutation["matrix_entry_plus_one_residual"]] == [
        [*coeff] for dual in binder["dual_target_rows_and_coefficients"]
        for r, coeff in dual if r == row]
    report = {"schema": "direct-theta12-full-j5-exact-dual-independent-v1",
              "passed": True, "exact_pivot_matrix_shape": [559, 683],
              "exact_pivot_matrix_nonzero_entries": len(entries),
              "dual_supports": [199, 199],
              "correction_columns_annihilated": 633,
              "source_relations_pulled_back": 50,
              "source_scalar_rank_two_determinant": [determinant.numerator, determinant.denominator],
              "matrix_sha256": sha(MATRIX), "rhs_sha256": sha(RHS),
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (BINDER, EXPORT)},
              "scope": "Independent row-oriented exact rational reassembly from original low/j3/j4/j5 correction and momentum/scalar sector receipts, including one common normalization across each k5 j4+j5 column. The selected 559×683 matrix and RHS match immutable producer hashes; both 199-row target duals annihilate all633 corrections and pull back exactly to the two real j3 scalar rows on50 lower-compatible relations, with nonzero two-coordinate determinant and matrix-entry mutation. This is a necessary regular fixed-parent first-lift exclusion for j3 scalar head, not full off-shell closure or all scalar grades."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
