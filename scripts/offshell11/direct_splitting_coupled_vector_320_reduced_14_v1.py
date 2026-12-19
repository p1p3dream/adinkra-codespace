#!/usr/bin/env python3
"""Compact charge-banded 14-by-15 scalar-image gate at unit momentum."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
FULL = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_120_matrix_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_reduced_14_v1.json"
CHARGES = (-7, -5, -3, -1, 1, 3, 5, 7)
EXPECTED = (2, 3, 1, 1, 1, 1, 3, 2)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select_rows(rows):
    """Incremental exact rational row selection, independent of producer."""
    from fractions import Fraction
    pivots = {}
    selected = []
    for index, raw in enumerate(rows):
        residual = [Fraction(value) for value in raw]
        for lead in sorted(pivots):
            factor = residual[lead]
            if factor:
                residual = [a - factor * b for a, b in
                            zip(residual, pivots[lead])]
        lead = next((i for i, value in enumerate(residual) if value), None)
        if lead is not None:
            divisor = residual[lead]
            pivots[lead] = [value / divisor for value in residual]
            selected.append(index)
    return selected


def main():
    assert not OUT.exists()
    full = json.loads(FULL.read_text())
    assert full["passed"] and full["coupled_projected_rank"] == 13
    raw = full["all_target_raw_rows"]
    selected = []
    charge_stats = []
    for q, expected in zip(CHARGES, EXPECTED):
        block = [(key, row) for key, row in raw
                 if fock.charge(key[2]) == q]
        chosen = select_rows([row for _, row in block])
        assert len(chosen) == expected
        selected.extend(block[index] for index in chosen)
        charge_stats.append({"target_charge": q, "raw_rows": len(block),
                             "reduced_rows": len(chosen)})
    assert len(selected) == 14
    matrix = [row for _, row in selected]
    assert len(select_rows(matrix)) == 13
    transpose_rows = {
        source: {target: matrix[target][source] for target in range(14)
                 if matrix[target][source]}
        for source in range(15)
    }
    left_rank, left_kernel = exact_kernel(transpose_rows, 14)
    assert left_rank == 13 and len(left_kernel) == 1
    relation = left_kernel[0]
    assert all(sum(relation[i] * matrix[i][j]
                   for i in range(14)) == 0 for j in range(15))
    image = full["filtered_image_selected_weight_row"]
    assert len(select_rows(matrix + [image])) == 14
    for vector in full["exact_kernel_basis"]:
        assert all(sum(a * b for a, b in zip(row, vector)) == 0
                   for row in matrix)
    result = {
        "schema": "coupled-vector-320-reduced-14-v1",
        "passed": True,
        "momentum": "p=e0",
        "source_columns": 15,
        "target_rows": 14,
        "charge_blocks": charge_stats,
        "literal_target_coordinate_keys": [key for key, _ in selected],
        "projected_matrix": matrix,
        "filtered_image_row": image,
        "projected_rank": 13,
        "augmented_rank": 14,
        "one_left_row_relation": relation,
        "kernel_basis": full["exact_kernel_basis"],
        "image_on_kernel": full["filtered_image_on_kernel_basis"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (FULL, Path(__file__))},
        "boundary": "Compact exact row-equivalent matrix at unit nonnull momentum. The left relation depends on selected literal target coordinates; it is not a covariant Bianchi operator or a split-null Smith presentation.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "rank": [13, 14],
                      "relation": relation}))


if __name__ == "__main__":
    main()
