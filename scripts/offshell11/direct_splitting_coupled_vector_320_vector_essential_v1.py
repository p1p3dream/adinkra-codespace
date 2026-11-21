#!/usr/bin/env python3
"""Exact graph theorem for the two vector compensator 120 source slots."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from direct_splitting_coupled_vector_320_reduced_14_v1 import select_rows

ROOT = Path(__file__).resolve().parents[2]
REDUCED = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_reduced_14_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_vector_essential_v1.json"
VECTOR_COLUMNS = (1, 11)
PRIMES = (1000003, 1000033, 1000037)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det_mod(matrix, p):
    n = len(matrix)
    work = [[value % p for value in row] for row in matrix]
    assert all(len(row) == n for row in work)
    result = 1
    for col in range(n):
        pivot = next((r for r in range(col, n) if work[r][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            work[col], work[pivot] = work[pivot], work[col]
            result = -result
        value = work[col][col]
        result = result * value % p
        inverse = pow(value, p - 2, p)
        for r in range(col + 1, n):
            factor = work[r][col] * inverse % p
            if factor:
                work[r] = [(a - factor * b) % p
                           for a, b in zip(work[r], work[col])]
    return result % p


def main():
    assert not OUT.exists()
    data = json.loads(REDUCED.read_text())
    assert data["passed"] and data["projected_rank"] == 13
    matrix = data["projected_matrix"]
    strict_columns = [i for i in range(15) if i not in VECTOR_COLUMNS]
    strict = [[row[i] for i in strict_columns] for row in matrix]
    rows = select_rows(strict)
    assert len(rows) == 13
    minor = [[strict[i][j] for j in range(13)] for i in rows]
    residues = [det_mod(minor, p) for p in PRIMES]
    assert any(residues)
    kernel = data["kernel_basis"]
    vector_projection = [[vector[i] for i in VECTOR_COLUMNS]
                         for vector in kernel]
    determinant = (vector_projection[0][0] * vector_projection[1][1]
                   - vector_projection[0][1] * vector_projection[1][0])
    assert determinant != 0
    assert all(any(value for value in source)
               for source in vector_projection)
    assert any(data["image_on_kernel"])
    result = {
        "schema": "coupled-vector-320-vector-essential-v1",
        "passed": True,
        "momentum": "p=e0, then generic nonnull by covariance and weighted homogeneity",
        "vector_column_indices": list(VECTOR_COLUMNS),
        "strict_fourform_column_indices": strict_columns,
        "strict_fourform_projected_rank": 13,
        "strict_fourform_source_multiplicity": 13,
        "strict_nonzero_minor_target_row_indices": rows,
        "minor_primes": list(PRIMES),
        "strict_minor_residues": residues,
        "coupled_kernel_dimension": 2,
        "kernel_to_vector_projection_matrix": vector_projection,
        "kernel_to_vector_projection_determinant": determinant,
        "filtered_image_on_kernel": data["image_on_kernel"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (REDUCED, Path(__file__))},
        "boundary": "Graph theorem only in the Spin10 three-form 120 isotypic block at generic nonnull momentum. It does not exclude pure four-form kernels in other types, nor determine the split-null integral graph or off-shell irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "strict_rank": 13,
                      "vector_projection_determinant": determinant}))


if __name__ == "__main__":
    main()
