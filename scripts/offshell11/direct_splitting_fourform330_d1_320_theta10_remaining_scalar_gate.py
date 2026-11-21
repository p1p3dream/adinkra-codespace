#!/usr/bin/env python3
"""Exact L330 scalar screen on the certified 46D j0..4 necessary lift kernel."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def read(name):
    path = BASE / name
    return json.loads(path.read_text()), sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def pair(value):
    return [value.numerator, value.denominator]


def row_rank(rows):
    basis = {}
    independent = []
    for source_row, row in enumerate(rows):
        work = {i: value for i, value in enumerate(row) if value}
        while work:
            pivot = min(work)
            if pivot not in basis:
                scale = work[pivot]
                basis[pivot] = {i: value / scale for i, value in work.items()}
                independent.append(source_row)
                break
            factor = work[pivot]
            for i, value in basis[pivot].items():
                work[i] = work.get(i, Fraction(0)) - factor * value
                if not work[i]:
                    del work[i]
    return len(basis), independent, sorted(basis)


def determinant(matrix):
    work = [list(row) for row in matrix]
    size = len(work)
    result = Fraction(1)
    for column in range(size):
        pivot = next((row for row in range(column, size) if work[row][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            result = -result
        value = work[column][column]
        result *= value
        for row in range(column + 1, size):
            if not work[row][column]:
                continue
            factor = work[row][column] / value
            for index in range(column + 1, size):
                work[row][index] -= factor * work[column][index]
            work[row][column] = Fraction(0)
    return result


def main():
    gate, gate_hash = read("theta10_whole50_full_j4_gate_v3.json")
    relation, relation_hash = read("theta10_j0123_lift_relation_basis.json")
    target, target_hash = read("theta10_scalar_target_all17_physical_pivots.json")
    labels = [tuple(x) for x in relation["source_labels"]]
    kernels = [{i: q(v) for i, v in row} for row in relation["p0_kernel_vectors"]]
    lower = [{i: q(v) for i, v in row} for row in relation["fifty_joint_relations"]]
    obstruction = [{i: q(v) for i, v in row} for row in gate["obstruction_rows_on_50"]]
    pivots = gate["obstruction_pivot_relation_indices"]
    assert len(labels) == 650 and len(kernels) == 53 and len(lower) == 50
    assert len(obstruction) == len(pivots) == 4
    assert [[row.get(pivot, 0) for pivot in pivots] for row in obstruction] == [
        [Fraction(int(i == j)) for j in range(4)] for i in range(4)
    ]
    free = [i for i in range(50) if i not in pivots]
    assert len(free) == 46
    leading = []
    for free_index in free:
        lower_coordinates = {free_index: Fraction(1)}
        for row, pivot in zip(obstruction, pivots):
            if row.get(free_index):
                lower_coordinates[pivot] = -row[free_index]
        source = defaultdict(Fraction)
        for index, weight in lower_coordinates.items():
            for column, value in lower[index].items():
                if column < 249:
                    continue
                for source_index, kernel_value in kernels[column - 249].items():
                    source[source_index] += weight * value * kernel_value
        leading.append({i: v for i, v in source.items() if v})
    assert all(leading)
    leading_dense = [[vector.get(i, Fraction(0)) for i in range(650)] for vector in leading]
    leading_rank, _, _ = row_rank(leading_dense)
    assert leading_rank == 46

    scalar_rows = []
    missing = []
    bindings = {
        "theta10_whole50_full_j4_gate_v3.json": gate_hash,
        "theta10_j0123_lift_relation_basis.json": relation_hash,
        "theta10_scalar_target_all17_physical_pivots.json": target_hash,
    }
    for grade in range(3, 9):
        count = target["by_radical_degree"][grade]["invariant_dimension"]
        rows = [[Fraction(0) for _ in range(46)] for _ in range(2 * count)]
        for source_degree in range(grade, min(grade + 3, 11)):
            for typ, branch in (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126")):
                name = f"theta10_scalar_all_j{grade}_k{source_degree}_{branch}.json"
                path = BASE / name
                relevant = [(index, copy, vector[index])
                            for vector in leading for index in vector
                            for k, label, b, copy in (labels[index],)
                            if k == source_degree and label == typ and b == branch]
                if not relevant:
                    continue
                if not path.exists():
                    missing.append(name)
                    continue
                data, digest = read(name)
                assert data["passed"] and data["target_radical_degree"] == grade
                assert data["radical_degree"] == source_degree and data["physical_branch"] == branch
                copies = {copy: i for i, copy in enumerate(data["copies"])}
                values = data["scalar_coordinate_values_rational_pairs"]
                assert len(values) == len(copies)
                for column, vector in enumerate(leading):
                    for index, weight in vector.items():
                        k, label, b, copy = labels[index]
                        if (k, label, b) != (source_degree, typ, branch):
                            continue
                        if copy not in copies:
                            missing.append(f"{name}:copy{copy}")
                            continue
                        for coordinate, value in enumerate(values[copies[copy]]):
                            rows[2 * coordinate][column] += weight * q(value[0])
                            rows[2 * coordinate + 1][column] += weight * q(value[1])
                bindings[name] = digest
        scalar_rows.append({
            "radical_degree": grade,
            "invariant_dimension": count,
            "real_imag_rows_on_46": [[pair(v) for v in row] for row in rows],
            "nonzero_rows": [i for i, row in enumerate(rows) if any(row)],
        })
    report = {
        "schema": "direct-splitting-fourform330-theta10-remaining-scalar-46d-v1",
        "passed": not missing,
        "leading_basis_dimension": 46,
        "leading_basis_rank": leading_rank,
        "free_lower_relation_indices": free,
        "leading_source_vectors": [
            [[i, pair(v)] for i, v in sorted(vector.items())] for vector in leading
        ],
        "by_radical_degree": scalar_rows,
        "missing_sectors": sorted(set(missing)),
        "bindings": bindings,
        "boundary": "Scalar image on the exact 46D necessary j0..4 first-lift kernel only. Missing sectors forbid a rank verdict; later lift, C_sigma, Fhat and physical quotient remain open.",
    }
    if not missing:
        all_rows = [[q(value) for value in row]
                    for grade in scalar_rows for row in grade["real_imag_rows_on_46"]]
        rank, independent_rows, pivot_columns = row_rank(all_rows)
        report["remaining_scalar_rank_on_46"] = rank
        report["scalar_independent_row_indices"] = independent_rows
        report["scalar_pivot_columns"] = pivot_columns
        minor = determinant([[all_rows[i][j] for j in pivot_columns]
                             for i in independent_rows])
        assert minor
        report["scalar_rank_minor_determinant"] = pair(minor)
        report["rank_by_grade"] = {
            str(grade["radical_degree"]): row_rank(
                [[q(value) for value in row] for row in grade["real_imag_rows_on_46"]]
            )[0] for grade in scalar_rows
        }
    output = BASE / "theta10_remaining_scalar_46d.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": sha256(output.read_bytes()).hexdigest(),
                      "passed": report["passed"],
                      "remaining_scalar_rank_on_46": report.get("remaining_scalar_rank_on_46"),
                      "missing": report["missing_sectors"],
                      "nonzero_rows": {x["radical_degree"]: x["nonzero_rows"] for x in scalar_rows}}))


if __name__ == "__main__":
    main()
