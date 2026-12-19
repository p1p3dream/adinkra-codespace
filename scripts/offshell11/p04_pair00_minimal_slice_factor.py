#!/usr/bin/env python3
"""Exact rank-145 factorization of one frozen P04 charge/momentum slice."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P04/first-slice-20261030/p04-defect.bin"
RANK = ROOT / "docs/11d-offshell-work/P04/first-slice-20261030/exact-rank.json"
OUT = ROOT / "results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/receipt.json"
SOURCE_SHA = "016737351f55f942b4a428fcbbbe7cfc0043d0df37d6c3a523777f46e07497d4"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(a: list[list[int]], b: list[int]) -> list[Fraction]:
    n = len(b)
    aug = [[Fraction(x) for x in row] + [Fraction(y)] for row, y in zip(a, b)]
    for c in range(n):
        p = next((r for r in range(c, n) if aug[r][c]), None)
        assert p is not None
        aug[c], aug[p] = aug[p], aug[c]
        z = aug[c][c]
        aug[c] = [x / z for x in aug[c]]
        for r in range(n):
            if r != c and aug[r][c]:
                z = aug[r][c]
                aug[r] = [x - z * y for x, y in zip(aug[r], aug[c])]
    return [row[n] for row in aug]


def main() -> None:
    assert sha(SOURCE) == SOURCE_SHA
    rank_receipt = json.loads(RANK.read_text())
    assert rank_receipt["rational_rank_upper"] == 145
    data = SOURCE.read_bytes()
    values = struct.unpack("<" + "i" * (352 * 352), data)
    m = [[values[(r + 32) * 352 + c + 32] for c in range(320)] for r in range(320)]
    assert sum(x != 0 for row in m for x in row) == 1790
    assert not any(values[(r + 32) * 352 + c] for r in range(320) for c in range(32))
    parent = list(range(640))

    def root(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for r, row in enumerate(m):
        for c, x in enumerate(row):
            if x:
                parent[root(320 + c)] = root(r)
    groups: dict[int, list[list[int]]] = defaultdict(lambda: [[], []])
    for r in range(320):
        groups[root(r)][0].append(r)
    for c in range(320):
        groups[root(320 + c)][1].append(c)
    a_terms: list[list[int]] = []
    b_terms: list[list[int]] = []
    pivot_columns: list[int] = []
    component_count = 0
    for rows, cols in sorted(groups.values(), key=lambda z: (z[0], z[1])):
        component_count += 1
        assert len(rows) <= 10 and len(cols) <= 10
        if not rows or not cols:
            continue
        block = [[m[r][c] for c in cols] for r in rows]
        _, local_pivots = rref(block, len(cols))
        k = len(local_pivots)
        if k == 0:
            continue
        basis = [[block[r][c] for c in local_pivots] for r in range(len(rows))]
        _, local_rows = rref([[basis[r][j] for r in range(len(rows))]
                              for j in range(k)], len(rows))
        assert len(local_rows) == k
        square = [[basis[r][j] for j in range(k)] for r in local_rows]
        first = len(pivot_columns)
        for j, local_col in enumerate(local_pivots):
            pivot_columns.append(cols[local_col])
            a_terms += [[rows[r], first + j, basis[r][j]] for r in range(len(rows))
                        if basis[r][j]]
        for local_col, global_col in enumerate(cols):
            rhs = [block[r][local_col] for r in local_rows]
            coeff = solve(square, rhs)
            assert all(sum(basis[r][j] * coeff[j] for j in range(k)) == block[r][local_col]
                       for r in range(len(rows)))
            for j, x in enumerate(coeff):
                if x:
                    b_terms.append([first + j, global_col, x.numerator, x.denominator])
    assert len(pivot_columns) == 145
    a_sparse: dict[int, list[tuple[int, int]]] = defaultdict(list)
    b_sparse: dict[int, list[tuple[int, Fraction]]] = defaultdict(list)
    for row, mid, x in a_terms:
        a_sparse[mid].append((row, x))
    for mid, col, num, den in b_terms:
        b_sparse[mid].append((col, Fraction(num, den)))
    reconstructed = [[Fraction(0) for _ in range(320)] for _ in range(320)]
    for mid in range(145):
        for row, x in a_sparse[mid]:
            for col, y in b_sparse[mid]:
                reconstructed[row][col] += x * y
    assert all(reconstructed[r][c] == m[r][c] for r in range(320) for c in range(320))
    assert a_terms and b_terms
    row, mid, _ = a_terms[0]
    mutation_col, mutation_coeff = b_sparse[mid][0]
    # Change one A coefficient by +1 without changing B.
    assert reconstructed[row][mutation_col] + mutation_coeff != m[row][mutation_col]
    max_num = max(abs(num) for _, _, num, _ in b_terms)
    max_den = max(den for _, _, _, den in b_terms)
    result = {
        "passed": True,
        "scope": "Exact frozen pair (0,0), p=e0, 320x320 gauge-quotient defect factorization only; no Lorentz-equivariant or global auxiliary family",
        "source_sha256": SOURCE_SHA,
        "rank_receipt_sha256": sha(RANK),
        "slice": {"charge_pair": [0, 0], "momentum": "e0", "dimension": 320,
                  "nonzero": 1790, "rational_rank": 145},
        "minimal_intermediate_dimension_at_this_slice": 145,
        "component_count": component_count,
        "pivot_columns": pivot_columns,
        "A_shape": [320, 145], "B_shape": [145, 320],
        "A_terms_row_mid_integer": a_terms,
        "B_terms_mid_col_num_den": b_terms,
        "maximum_abs_B_numerator": max_num,
        "maximum_B_denominator": max_den,
        "exact_reconstructed_cells": 320 * 320,
        "one_entry_A_mutation_detected_at": [row, mutation_col],
        "representation_warning": "145 is not a sum of irreducible Spin10 dimensions 16+,16-,144+,144- in the transverse 320; the fixed charge-pair image is not a Spin10 subrepresentation. Covariant auxiliary design requires the full charge-pair tensor defect, not this factor space alone."
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(OUT, "rank", len(pivot_columns), "A", len(a_terms), "B", len(b_terms),
          "max_den", max_den)


if __name__ == "__main__":
    main()
