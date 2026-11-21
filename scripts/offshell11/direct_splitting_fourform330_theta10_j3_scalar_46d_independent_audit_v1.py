#!/usr/bin/env python3
"""Separate exact j3 scalar image on the j0..4 necessary 46D source space."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from direct_splitting_fourform330_theta10_whole50_full_j4_independent_audit_v1 import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta10_j3_scalar_46d_independent_audit_v1.json"


def q(value):
    return Fraction(value[0], value[1])


def main():
    bindings = {}

    def get(name):
        path = BASE / name
        bindings[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
        data = json.loads(path.read_text())
        assert data.get("passed") is True, name
        return data

    producer = get("theta10_j3_scalar_46d_v1.json")
    lower = get("theta10_j0123_lift_relation_basis.json")
    gate = get("theta10_whole50_full_j4_gate_v3.json")
    target = get("theta10_j3_scalar_target_independent_audit.json")
    assert target["abstract_singlet_multiplicity"] == 2
    assert target["pivot_matrix"] == [[[-8, 0], [0, 0]], [[0, 0], [-8, 0]]]
    labels = [tuple(x) for x in lower["source_labels"]]
    assert len(labels) == 650 and len(set(labels)) == 650
    kernel = [{int(i): q(x) for i, x in vector} for vector in lower["p0_kernel_vectors"]]
    relations = [{int(i): q(x) for i, x in vector} for vector in lower["fifty_joint_relations"]]
    obstruction = [{int(i): q(x) for i, x in vector} for vector in gate["obstruction_rows_on_50"]]
    pivots = gate["obstruction_pivot_relation_indices"]
    assert len(kernel) == 53 and len(relations) == 50 and len(obstruction) == len(pivots) == 4
    assert [[row.get(pivot, 0) for pivot in pivots] for row in obstruction] == [[Fraction(int(i == j)) for j in range(4)] for i in range(4)]
    free = [i for i in range(50) if i not in pivots]
    assert len(free) == 46
    leading = []
    for selected in free:
        coordinate = {selected: Fraction(1)}
        for row, pivot in zip(obstruction, pivots):
            if row.get(selected):
                coordinate[pivot] = -row[selected]
        source = {}
        for index, weight in coordinate.items():
            for correction_or_kernel, value in relations[index].items():
                if correction_or_kernel < 249:
                    continue
                for source_index, kernel_weight in kernel[correction_or_kernel - 249].items():
                    source[source_index] = source.get(source_index, 0) + weight * value * kernel_weight
        leading.append({i: value for i, value in source.items() if value})
    assert rank([[row.get(i, 0) for i in range(650)] for row in leading]) == 46
    assert [sorted([[i, [x.numerator, x.denominator]] for i, x in row.items()]) for row in leading] == producer["leading_source_vectors"]

    sectors = {}
    for k in (3, 4, 5):
        for external, branch in (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126")):
            name = f"theta10_scalar_all_j3_k{k}_{branch}.json"
            data = get(name)
            assert data["radical_degree"] == k and data["target_radical_degree"] == 3
            assert data["external_type"] == external and data["physical_branch"] == branch
            copies = data["copies"]
            assert len(copies) == len(set(copies)) == len(data["scalar_coordinate_values_rational_pairs"])
            assert all(len(row) == 2 for row in data["scalar_coordinate_values_rational_pairs"])
            sectors[k, external, branch] = (dict(zip(copies, data["scalar_coordinate_values_rational_pairs"])), name)

    rows = [[Fraction(0)] * 46 for _ in range(4)]
    source_sector_hits = {}
    for column, source in enumerate(leading):
        for index, weight in source.items():
            k, external, branch, copy = labels[index]
            if k not in (3, 4, 5):
                continue
            values = sectors[k, external, branch][0][copy]
            source_sector_hits[k, branch] = source_sector_hits.get((k, branch), 0) + 1
            for coordinate, pair in enumerate(values):
                rows[2 * coordinate][column] += weight * q(pair[0])
                rows[2 * coordinate + 1][column] += weight * q(pair[1])
    assert rows == [[q(x) for x in row] for row in producer["j3_scalar_real_imag_rows_on_46"]]
    assert rows[1] == rows[3] == [Fraction(0)] * 46
    assert rank(rows) == 2
    minor = rows[0][6] * rows[2][7] - rows[0][7] * rows[2][6]
    assert minor == Fraction(35362710831753068544, 52018441)
    assert producer["rank_minor_rows"] == [0, 2] and producer["rank_minor_columns"] == [6, 7]
    assert producer["target_pivot_masks"] == target["pivot_masks"]
    # A one-unit mutation of either detecting scalar response changes the minor.
    assert rows[2][7] and minor + rows[2][7] != minor

    report = {
        "schema": "theta10_j3_scalar_46d_independent_audit_v1",
        "passed": True,
        "scope": "Independent exact reconstruction of the 46D j0..4 necessary leading space, all twelve j3 scalar source sectors, two physical scalar target pivots, complete 4x46 real/imag image and rank-two minor. This proves only j3 scalar survival on the necessary j0..4 lift kernel; j5+ lift and all other scalar grades remain open. Sector adjoint receipts are hash-bound, not all regenerated by original physical transport.",
        "leading_basis_dimension": 46,
        "j3_scalar_invariant_dimension": 2,
        "j3_scalar_rank_on_46": 2,
        "nonzero_real_imag_rows": [0, 2],
        "minor_rows": [0, 2],
        "minor_columns": [6, 7],
        "minor": [minor.numerator, minor.denominator],
        "sector_receipts": len(sectors),
        "input_sha256": bindings,
    }
    assert not OUT.exists(), OUT
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
