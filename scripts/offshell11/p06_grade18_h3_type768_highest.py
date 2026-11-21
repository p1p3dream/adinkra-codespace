#!/usr/bin/env python3
"""Exact four-copy Spin9 type768 highest correction basis at N3."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade24_h3_type768_highest_gate import sw, vw, spin_raise, vector_raise

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CHARACTER = BASE / "actual-image-curvature-fourform-grade18-h3-type768-character.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inversion_sign(values: list[int]) -> int:
    return -1 if sum(values[i] > values[j] for i in range(len(values))
                     for j in range(i + 1, len(values))) & 1 else 1


def raise_tensor(key: tuple[tuple[int, ...], tuple[int, ...]], root: int, kind: str):
    vectors, spinors = key
    out = defaultdict(int)
    for slot, index in enumerate(vectors):
        moved = vector_raise(index, root)
        if moved is None:
            continue
        changed = list(vectors)
        changed[slot] = moved[0]
        if kind == "84" and len(set(changed)) != 3:
            continue
        phase = inversion_sign(changed) if kind == "84" else 1
        out[(tuple(sorted(changed)), spinors)] += moved[1] * phase
    for slot, index in enumerate(spinors):
        moved = spin_raise(index, root)
        if moved is None:
            continue
        changed = list(spinors)
        changed[slot] = moved
        if len(set(changed)) != 3:
            continue
        out[(vectors, tuple(sorted(changed)))] += inversion_sign(changed)
    return {key: value for key, value in out.items() if value}


def weight(key):
    vectors, spinors = key
    return tuple(sum(vw(v)[axis] for v in vectors) + sum(sw(s)[axis] for s in spinors)
                 for axis in range(4))


def rref_nullspace(rows: list[list[int]], width: int):
    matrix = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    rank = 0
    for column in range(width):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        value = matrix[rank][column]
        matrix[rank] = [x / value for x in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][column]:
                value = matrix[i][column]
                matrix[i] = [x - value * y for x, y in zip(matrix[i], matrix[rank])]
        pivots.append(column)
        rank += 1
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -matrix[row][free]
        denominator = math.lcm(*(x.denominator for x in vector))
        integers = [int(x * denominator) for x in vector]
        divisor = math.gcd(*integers)
        basis.append([x // divisor for x in integers])
    return rank, basis


def solve(kind: str):
    vectors = (itertools.combinations(range(9), 3) if kind == "84"
               else itertools.combinations_with_replacement(range(9), 2))
    columns = [(tuple(v), tuple(s)) for v in vectors
               for s in itertools.combinations(range(16), 3)
               if weight((v, s)) == TARGET]
    expected = 52 if kind == "84" else 21
    assert len(columns) == expected
    images = [[raise_tensor(key, root, kind) for key in columns] for root in range(4)]
    rows = []
    row_counts = []
    for block in images:
        keys = sorted(set().union(*(set(col) for col in block)))
        row_counts.append(len(keys))
        rows.extend([[col.get(key, 0) for col in block] for key in keys])
    rank, kernel = rref_nullspace(rows, len(columns))
    assert len(kernel) == (3 if kind == "84" else 1)
    highest = []
    for vector in kernel:
        source = {key: coefficient for key, coefficient in zip(columns, vector) if coefficient}
        assert source
        for block in images:
            assert all(sum(vector[i] * col.get(key, 0) for i, col in enumerate(block)) == 0
                       for key in set().union(*(set(col) for col in block)))
        highest.append([[[*key[0]], [*key[1]], coefficient] for key, coefficient in sorted(source.items())])
    return {"weight_columns": len(columns), "raising_rows_by_root": row_counts,
            "raising_rank": rank, "highest_multiplicity": len(kernel),
            "highest_vectors": highest}


def main() -> None:
    character = json.loads(CHARACTER.read_text())
    assert character["passed"] and character["type768_multiplicities"] == {
        "84_tensor_Lambda3_16": 3, "44_tensor_Lambda3_16": 1}
    results = {"84": solve("84"), "44": solve("44")}
    receipt = {
        "schema": "p06-grade18-h3-type768-highest-v1", "passed": True,
        "target_doubled_highest": TARGET,
        "envelopes": results,
        "character_receipt_sha256": sha(CHARACTER),
        "scope": "Complete four-copy abstract Spin9 highest source basis in physical84/44 tensor radical Lambda3 spinor16. Typed Morita adapter, C_sigma, and Fhat correction image remain open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), {k: (v["weight_columns"], v["raising_rank"], v["highest_multiplicity"])
                     for k, v in results.items()})


if __name__ == "__main__":
    main()
