#!/usr/bin/env python3
"""Independent row, kernel, and modular-minor audit of the full 120 matrix."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MATRIX = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_120_matrix_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_full_120_independent_verify_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det_mod(matrix, p):
    work = [[int(x) % p for x in row] for row in matrix]
    n = len(work)
    assert all(len(row) == n for row in work)
    answer = 1
    for k in range(n):
        pivot = k
        while pivot < n and not work[pivot][k]:
            pivot += 1
        if pivot == n:
            return 0
        if pivot != k:
            work[k], work[pivot] = work[pivot], work[k]
            answer = -answer
        value = work[k][k]
        answer = answer * value % p
        for i in range(k + 1, n):
            multiplier = work[i][k] * pow(value, p - 2, p) % p
            for j in range(k, n):
                work[i][j] = (work[i][j] - multiplier * work[k][j]) % p
    return answer % p


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def main():
    assert not OUT.exists()
    data = json.loads(MATRIX.read_text())
    assert data["passed"] and data["schema"] == "coupled-vector-320-full-120-matrix-v1"
    assert data["source_highest_columns"] == 15
    raw = data["all_target_raw_rows"]
    assert len(raw) == data["target_raw_spatial_rows"] == 12748
    assert len({tuple(key) for key, _ in raw}) == len(raw)
    assert all(len(key) == 3 and 1 <= key[0] <= 10 and
               0 <= key[1] < 32 and 0 <= key[2] < 65536 and
               len(row) == 15 and any(row) for key, row in raw)
    kernel = data["exact_kernel_basis"]
    image = data["filtered_image_selected_weight_row"]
    assert len(kernel) == 2 and all(len(vector) == 15 for vector in kernel)
    assert kernel[0] != kernel[1] and any(kernel[0]) and any(kernel[1])
    # Both kernel vectors have disjoint nonzero column support, so they
    # are independent without relying on the producer's elimination.
    assert not set(i for i, v in enumerate(kernel[0]) if v) & set(
        i for i, v in enumerate(kernel[1]) if v
    )
    zero_checks = 0
    for _, row in raw:
        for vector in kernel:
            assert dot(row, vector) == 0
            zero_checks += 1
    image_values = [dot(image, vector) for vector in kernel]
    assert image_values == data["filtered_image_on_kernel_basis"]
    assert any(image_values)
    selected = data["independent_target_rows"]
    assert len(selected) == 13
    raw_lookup = {tuple(key): row for key, row in raw}
    assert all(raw_lookup[tuple(key)] == row for key, row in selected)
    columns13 = data["rank_minor_source_column_indices"]
    columns14 = data["augmented_minor_source_column_indices"]
    assert len(columns13) == 13 and len(columns14) == 14
    assert len(set(columns13)) == 13 and len(set(columns14)) == 14
    rows13 = [row for _, row in selected]
    primes = data["minor_primes"]
    residues13 = [det_mod([[row[j] for j in columns13]
                           for row in rows13], p) for p in primes]
    residues14 = [det_mod([[row[j] for j in columns14]
                           for row in rows13 + [image]], p) for p in primes]
    assert residues13 == data["rank_minor_residues"]
    assert residues14 == data["augmented_minor_residues"]
    assert any(residues13) and any(residues14)
    # Two independent null vectors give rank at most 13; a nonzero
    # 13-minor gives rank at least 13. The image row raises it to 14.
    result = {
        "schema": "coupled-vector-320-full-120-independent-verify-v1",
        "passed": True,
        "target_rows_checked": len(raw),
        "exact_kernel_zero_dots_checked": zero_checks,
        "independent_kernel_vectors": 2,
        "certified_projected_rank": 13,
        "certified_augmented_rank": 14,
        "filtered_image_on_kernel": image_values,
        "minor_primes": primes,
        "rank13_minor_residues": residues13,
        "rank14_augmented_minor_residues": residues14,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MATRIX, Path(__file__))},
        "boundary": "Independent arithmetic audit of the saved 15-column matrix, not an independent construction of its operator entries or a null-DVR calculation.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "ranks": [13, 14],
                      "zero_dots": zero_checks}))


if __name__ == "__main__":
    main()
