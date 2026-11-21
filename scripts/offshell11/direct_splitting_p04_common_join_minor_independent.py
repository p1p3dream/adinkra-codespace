#!/usr/bin/env python3
"""Independent exact minor for the frozen three-form first-jet commutant."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FORM1 = ROOT / "results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_v1.json"
FORM23 = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101/receipt.json"
OUTPUT = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101/common_join_minor_independent_v1.json"


def embed(row, form):
    values = [Fraction(value) for value in row]
    out = [Fraction(0)] * 14
    out[:2] = values[:2]
    out[2 + 4 * (form - 1) : 2 + 4 * form] = values[2:]
    return out


def determinant(matrix):
    work = [row[:] for row in matrix]
    product = Fraction(1)
    for col in range(len(work)):
        pivot_row = next((row for row in range(col, len(work)) if work[row][col]), None)
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != col:
            work[col], work[pivot_row] = work[pivot_row], work[col]
            product = -product
        pivot = work[col][col]
        product *= pivot
        for row in range(col + 1, len(work)):
            scale = work[row][col] / pivot
            if not scale:
                continue
            for next_col in range(col + 1, len(work)):
                work[row][next_col] -= scale * work[col][next_col]
            work[row][col] = Fraction(0)
    return product


def main():
    form1 = json.loads(FORM1.read_text())
    form23 = json.loads(FORM23.read_text())
    rows = []
    for form in (1, 2, 3):
        block = form1 if form == 1 else form23["blocks"][form - 2]
        rows.extend(embed(record["row"], form) for record in block["X_independent_rows"])
    rows.append(embed(form1["Y_new_independent_rows"][0]["row"], 1))
    assert len(rows) == 13
    minor = determinant([row[:13] for row in rows])
    identity = [1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1]
    assert all(sum(a * b for a, b in zip(row, identity)) == 0 for row in rows)
    assert minor == Fraction(243, 2662)
    result = {
        "schema": "direct-splitting-p04-common-join-independent-minor-v1",
        "passed": True,
        "source_sha256": {
            "form11_rank": hashlib.sha256(FORM1.read_bytes()).hexdigest(),
            "form23_receipt": hashlib.sha256(FORM23.read_bytes()).hexdigest(),
        },
        "selected_rows": "Four X rows from each repeated form, followed by the first form11 Y row",
        "minor_deleted_column": 13,
        "minor_determinant": str(minor),
        "identity_annihilates_rows": True,
        "conclusion": "The selected first-jet system has rank at least 13; the identity vector gives the upper bound 13.",
    }
    OUTPUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUTPUT, hashlib.sha256(OUTPUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
