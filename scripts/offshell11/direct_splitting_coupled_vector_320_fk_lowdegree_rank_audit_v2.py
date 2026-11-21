#!/usr/bin/env python3
"""Independent rational ranks, minors and kernels for FK low-degree factor blocks."""

from __future__ import annotations

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
INPUTS = [BASE / f for f in (
    "coupled_vector_320_fk_n1_highest_block_v2.json",
    "coupled_vector_320_fk_degree2_factor_block_v1.json",
    "coupled_vector_320_fk_degree3_factor_block_v1.json",
    "coupled_vector_320_fk_degree4_factor_block_v1.json",
)]
OUT = BASE / "coupled_vector_320_fk_lowdegree_rank_audit_v2.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rref(matrix: list[list[int]]) -> tuple[list[list[Fraction]], list[int]]:
    a = [[Fraction(z) for z in row] for row in matrix]
    pivots = []
    rank = 0
    for col in range(len(a[0])):
        pivot = next((row for row in range(rank, len(a)) if a[row][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        value = a[rank][col]
        a[rank] = [z / value for z in a[rank]]
        for row in range(len(a)):
            if row != rank and a[row][col]:
                value = a[row][col]
                a[row] = [a[row][j] - value * a[rank][j]
                          for j in range(len(a[0]))]
        pivots.append(col)
        rank += 1
    return a, pivots


def determinant(matrix: list[list[int]]) -> int:
    a = [row[:] for row in matrix]
    n = len(a)
    if n == 0:
        return 1
    sign = previous = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap = next((row for row in range(k + 1, n) if a[row][k]), None)
            if swap is None:
                return 0
            a[k], a[swap] = a[swap], a[k]
            sign = -sign
        for row in range(k + 1, n):
            for col in range(k + 1, n):
                numerator = a[row][col] * a[k][k] - a[row][k] * a[k][col]
                assert numerator % previous == 0
                a[row][col] = numerator // previous
        for row in range(k + 1, n):
            a[row][k] = 0
        previous = a[k][k]
    return sign * a[-1][-1]


def primitive(vector: list[Fraction]) -> list[int]:
    multiple = math.lcm(*(z.denominator for z in vector))
    result = [int(multiple * z) for z in vector]
    common = math.gcd(*result)
    result = [z // common for z in result]
    if next(z for z in result if z) < 0:
        result = [-z for z in result]
    return result


def audit(matrix: list[list[int]], label: str):
    a, pivots = rref(matrix)
    rank = len(pivots)
    null = []
    for free in range(len(matrix[0])):
        if free in pivots:
            continue
        vector = [Fraction(0) for _ in range(len(matrix[0]))]
        vector[free] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -a[row][free]
        integral = primitive(vector)
        assert all(sum(matrix[row][col] * integral[col]
                       for col in range(len(integral))) == 0
                   for row in range(len(matrix)))
        null.append(integral)
    rows = []
    for row in range(len(matrix)):
        if len(rref([matrix[j] for j in rows + [row]])[1]) > len(rows):
            rows.append(row)
    assert len(rows) == rank
    columns = []
    for col in range(len(matrix[0])):
        transposed = [[matrix[row][j] for row in rows] for j in columns + [col]]
        if len(rref(transposed)[1]) > len(columns):
            columns.append(col)
    assert len(columns) == rank
    minor = determinant([[matrix[row][col] for col in columns] for row in rows])
    assert minor != 0
    return {"label": label, "shape": [len(matrix), len(matrix[0])],
            "exact_rank": rank, "kernel_dimension": len(null),
            "primitive_kernel_basis": null,
            "nonzero_minor_rows": rows,
            "nonzero_minor_columns": columns,
            "nonzero_minor_determinant": str(minor)}


def main() -> None:
    assert not OUT.exists()
    n1, n2, n3, n4 = [json.loads(path.read_text()) for path in INPUTS]
    assert n1["passed"] and n2["passed"] and n3["passed"] and n4["passed"]
    blocks = [("degree1_spinor", n1["coefficient_numerators"],
               n1["exact_coefficient_rank"])]
    for degree, payload in ((2, n2), (3, n3), (4, n4)):
        for block in payload["blocks"]:
            blocks.append((f"degree{degree}_{block['weight_doubled']}",
                           block["coefficient_numerators"],
                           block["exact_coefficient_rank"]))
    records = []
    for label, raw, claimed_rank in blocks:
        assert all(real == 0 for row in raw for real, _ in row)
        matrix = [[imag for _, imag in row] for row in raw]
        record = audit(matrix, label)
        assert record["exact_rank"] == claimed_rank
        records.append(record)
    assert [x["exact_rank"] for x in records] == [5, 4, 6, 10, 7, 5, 4, 5, 6, 1]
    assert [x["kernel_dimension"] for x in records] == [0, 1, 2, 1, 1, 1, 1, 0, 1, 1]
    report = {
        "schema": "coupled-vector-320-fk-lowdegree-rank-audit-v2",
        "passed": True,
        "blocks": records,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (*INPUTS, Path(__file__))},
        "boundary": "Independent exact rational arithmetic audit of ten saved coefficient matrices, with nonzero minors and primitive null vectors. It does not independently recompute their operator entries or prove that diagonal special-fiber kernels lift through off-diagonal radical terms or the regular DVR.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "ranks": [x["exact_rank"] for x in records],
                      "kernels": [x["kernel_dimension"] for x in records]}))


if __name__ == "__main__":
    main()
