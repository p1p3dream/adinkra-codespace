#!/usr/bin/env python3
"""Independent exact replay of the minimal frozen P04 slice factorization."""

from __future__ import annotations

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P04/first-slice-20261030/p04-defect.bin"
FACTOR = ROOT / "results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_p04_pair00_minimal_slice_factor_20261031/independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def modular_rank(rows: list[list[int]], prime: int) -> int:
    basis: dict[int, list[int]] = {}
    for source in rows:
        row = [x % prime for x in source]
        while any(row):
            pivot = next(i for i, value in enumerate(row) if value)
            prior = basis.get(pivot)
            if prior is None:
                inverse = pow(row[pivot], -1, prime)
                basis[pivot] = [(value * inverse) % prime for value in row]
                break
            scalar = row[pivot]
            row = [(value - scalar * old) % prime for value, old in zip(row, prior)]
    return len(basis)


def main() -> None:
    factor = json.loads(FACTOR.read_text())
    assert factor["passed"] and factor["minimal_intermediate_dimension_at_this_slice"] == 145
    raw = SOURCE.read_bytes()
    entries = struct.unpack("<" + "i" * (352 * 352), raw)
    original = [[entries[(r + 32) * 352 + c + 32] for c in range(320)] for r in range(320)]
    left = [[0] * 145 for _ in range(320)]
    right: list[dict[int, Fraction]] = [dict() for _ in range(145)]
    for row, mid, coefficient in factor["A_terms_row_mid_integer"]:
        assert left[row][mid] == 0
        left[row][mid] = coefficient
    for mid, col, num, den in factor["B_terms_mid_col_num_den"]:
        assert den > 0 and col not in right[mid]
        right[mid][col] = Fraction(num, den)
    assert modular_rank(left, 65521) == 145
    mismatches = 0
    for row in range(320):
        result: dict[int, Fraction] = {}
        for mid, coefficient in enumerate(left[row]):
            if coefficient:
                for col, value in right[mid].items():
                    result[col] = result.get(col, Fraction(0)) + coefficient * value
        for col in range(320):
            mismatches += result.get(col, Fraction(0)) != original[row][col]
    assert mismatches == 0
    assert sum(x != 0 for row in original for x in row) == 1790
    assert max(value.denominator for terms in right for value in terms.values()) <= 2
    receipt = {
        "schema": "p04-pair00-slice-factor-independent-audit-v1",
        "passed": True,
        "scope": "Only the frozen (0,0),p=e0 transverse fermion defect. A covariant auxiliary representation or full charge closure is not inferred.",
        "dimensions": [320, 145, 320],
        "source_nonzero": 1790,
        "exact_product_cells": 102400,
        "product_mismatches": mismatches,
        "left_factor_rank_mod_65521": 145,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (SOURCE, FACTOR)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
