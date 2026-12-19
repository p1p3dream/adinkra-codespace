#!/usr/bin/env python3
"""One-prime scalar screen on the full-j5 necessary relation kernel."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIME = 65521


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def qmod(value):
    numerator, denominator = value
    return numerator * pow(denominator, -1, PRIME) % PRIME


def rank(columns):
    if not columns:
        return 0
    basis = {}
    for source in columns:
        vector = np.array(source, dtype=np.int64)
        for pivot in sorted(basis):
            factor = int(vector[pivot])
            if factor:
                vector[pivot:] = (vector[pivot:] - factor * basis[pivot][pivot:]) % PRIME
        nz = np.flatnonzero(vector)
        if len(nz):
            pivot = int(nz[0])
            vector[pivot:] = vector[pivot:] * pow(int(vector[pivot]), -1, PRIME) % PRIME
            basis[pivot] = vector
    return len(basis)


def main():
    modular_path = BASE / "theta12_full_j5_mod_gate_v3.json"
    export_path = BASE / "theta12_full_j5_exact_pivot_export_v3.json"
    matrix_path = BASE / "theta12_full_j5_exact_pivot_matrix_v3.tsv"
    scalar_path = BASE / "theta10_remaining_scalar_46d.json"
    gate_path = BASE / "theta10_whole50_full_j4_gate_v3.json"
    modular = json.loads(modular_path.read_text())
    export = json.loads(export_path.read_text())
    scalar = json.loads(scalar_path.read_text())
    gate = json.loads(gate_path.read_text())
    assert all(item["passed"] for item in (modular, export, scalar, gate))
    assert export["matrix_sha256"] == digest(matrix_path)
    with matrix_path.open() as stream:
        rows, columns, nonzero = map(int, stream.readline().split())
        assert (rows, columns) == (559, 683)
        matrix = np.zeros((rows, columns), dtype=np.int64)
        count = 0
        for line in stream:
            row, column, numerator, denominator = map(int, line.split())
            matrix[row, column] = numerator * pow(denominator, -1, PRIME) % PRIME
            count += 1
        assert count == nonzero

    basis = {}
    coordinates = {}
    for column in range(633):
        vector = matrix[:, column].copy()
        for pivot in sorted(basis):
            factor = int(vector[pivot])
            if factor:
                vector[pivot:] = (vector[pivot:] - factor * basis[pivot][pivot:]) % PRIME
        nz = np.flatnonzero(vector)
        if len(nz):
            pivot = int(nz[0])
            vector[pivot:] = vector[pivot:] * pow(int(vector[pivot]), -1, PRIME) % PRIME
            basis[pivot] = vector
            coordinates[pivot] = np.zeros(50, dtype=np.int64)
    assert len(basis) == modular["correction_rank_mod_prime"] == 551
    kernel = []
    source_pivots = []
    for source in range(50):
        vector = matrix[:, 633 + source].copy()
        combination = np.zeros(50, dtype=np.int64)
        combination[source] = 1
        for pivot in sorted(basis):
            factor = int(vector[pivot])
            if factor:
                vector[pivot:] = (vector[pivot:] - factor * basis[pivot][pivot:]) % PRIME
                combination = (combination - factor * coordinates[pivot]) % PRIME
        nz = np.flatnonzero(vector)
        if len(nz):
            pivot = int(nz[0])
            inverse = pow(int(vector[pivot]), -1, PRIME)
            vector[pivot:] = vector[pivot:] * inverse % PRIME
            basis[pivot] = vector
            coordinates[pivot] = combination * inverse % PRIME
            source_pivots.append(source)
        else:
            kernel.append(combination.tolist())
    assert len(basis) == modular["correction_plus_source_rank_mod_prime"] == 559
    assert len(source_pivots) == 8 and len(kernel) == 42
    assert rank(kernel) == 42

    free = scalar["free_lower_relation_indices"]
    assert len(free) == 46
    obstruction = gate["obstruction_rows_on_50"]
    for relation in kernel:
        for row in obstruction:
            assert sum(relation[index] * qmod(value) for index, value in row) % PRIME == 0
    restricted = [[relation[index] for index in free] for relation in kernel]
    assert rank(restricted) == 42
    scalar_rows = []
    by_grade = {}
    for grade in scalar["by_radical_degree"]:
        rows_at_grade = []
        for row in grade["real_imag_rows_on_46"]:
            values = [sum(qmod(value) * coordinate
                          for value, coordinate in zip(row, relation)) % PRIME
                      for relation in restricted]
            scalar_rows.append(values)
            rows_at_grade.append(values)
        by_grade[str(grade["radical_degree"])] = {
            "rank_mod_prime": rank(rows_at_grade),
            "nonzero_rows": [index for index, row in enumerate(rows_at_grade) if any(row)],
        }
    total_rank = rank(scalar_rows)
    assert by_grade["3"]["rank_mod_prime"] == 0
    report = {
        "schema": "direct-splitting-fourform330-theta12-j5-survivor-scalar-mod-v1",
        "passed": True,
        "prime": PRIME,
        "correction_rank_mod_prime": 551,
        "source_obstruction_rank_mod_prime": len(source_pivots),
        "necessary_relation_kernel_dimension_mod_prime": len(kernel),
        "source_obstruction_pivot_relation_indices": source_pivots,
        "relation_kernel_basis_mod_prime": kernel,
        "remaining_scalar_rank_mod_prime": total_rank,
        "rank_by_grade": by_grade,
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in
                     (modular_path, export_path, matrix_path, scalar_path, gate_path)},
        "boundary": "One-prime scalar visibility on the j0..5 necessary relation kernel only. Nonzero modular rank does not certify characteristic-zero lift survival; exact j3 duals separately prove j3 exclusion. Later target grades and physical quotient remain open.",
    }
    out = BASE / "theta12_j5_survivor_scalar_mod_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)), "sha256": digest(out),
                      "kernel": len(kernel), "scalar_rank": total_rank,
                      "by_grade": by_grade}))


if __name__ == "__main__":
    main()
