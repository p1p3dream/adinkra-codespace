#!/usr/bin/env python3
"""Independent row-oriented modular audit of corrected theta6 selected images."""
from __future__ import annotations
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "theta6_selected_columns.json.gz"
AFFINE = BASE / "theta5_affine_sparse.json.gz"
RECEIPT = BASE / "theta6_image.json"
RANK = BASE / "theta5_sextic_affine_rank.json"
OUT = BASE / "theta6_selected_independent_audit.json"
MASK = (1 << 64) - 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def selected(a, alpha, mask):
    x = (mask * 0x9e3779b97f4a7c15 + (a * 32 + alpha + 1) * 0xbf58476d1ce4e5b9) & MASK
    x ^= x >> 30
    x = x * 0xbf58476d1ce4e5b9 & MASK
    x ^= x >> 27
    x = x * 0x94d049bb133111eb & MASK
    x ^= x >> 31
    return x % 32 == 0


def columns(path, filter_affine=False):
    with gzip.open(path, "rt") as handle:
        data = json.load(handle)
    out = []
    for records in data["columns"]:
        col = {}
        for a, alpha, mask, real, imaginary in records:
            if filter_affine and not selected(a, alpha, mask):
                continue
            col[(a, alpha, mask, 0)] = real
            col[(a, alpha, mask, 1)] = imaginary
        out.append(col)
    return out


def echelon(rows, column_count, prime):
    """Row-streamed sparse elimination, not producer column elimination."""
    pivots = {}
    for key in sorted(rows):
        row = {j: value % prime for j, value in rows[key].items()
               if j < column_count and value % prime}
        while row:
            lead = min(row)
            pivot = pivots.get(lead)
            if pivot is None:
                inv = pow(row[lead], -1, prime)
                pivots[lead] = {j: value * inv % prime for j, value in row.items()}
                break
            factor = row[lead]
            for j, value in pivot.items():
                new = (row.get(j, 0) - factor * value) % prime
                if new:
                    row[j] = new
                else:
                    row.pop(j, None)
    return len(pivots)


def minor_determinant(columns, witness, prime):
    rows = [tuple(x) for x in witness["rows"]]
    cols = witness["columns"]
    matrix = [[columns[j].get(row, 0) % prime for j in cols] for row in rows]
    assert len(matrix) == len(cols)
    det = 1
    for i in range(len(cols)):
        pivot = next((j for j in range(i, len(cols)) if matrix[j][i]), None)
        assert pivot is not None
        if pivot != i:
            matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
            det = -det
        value = matrix[i][i]
        det = det * value % prime
        inv = pow(value, -1, prime)
        for j in range(i + 1, len(cols)):
            factor = matrix[j][i] * inv % prime
            if factor:
                for k in range(i + 1, len(cols)):
                    matrix[j][k] = (matrix[j][k] - factor * matrix[i][k]) % prime
                matrix[j][i] = 0
    return det % prime


def main():
    source_receipt = json.loads(RECEIPT.read_text())
    affine_receipt = json.loads(RANK.read_text())
    assert sha(SOURCE) == source_receipt["selected_payload_sha256"]
    assert sha(RECEIPT) == affine_receipt["bindings"][str(RECEIPT.relative_to(ROOT))]
    source = columns(SOURCE)
    affine = columns(AFFINE, True)
    assert len(source) == 105 and len(affine) == 6
    assert [sum(bool(c.get((*key, 0), 0) or c.get((*key, 1), 0))
                for key in {(a, alpha, mask) for a, alpha, mask, _ in c})
            for c in source] == source_receipt["selected_image_support"]
    all_columns = source + affine
    rows = defaultdict(dict)
    for j, col in enumerate(all_columns):
        for key, value in col.items():
            if value:
                rows[key][j] = value
    ranks = {}
    for prime in (65521, 65537):
        src = echelon(rows, 105, prime)
        first_five = echelon(rows, 110, prime)
        all_six = echelon(rows, 111, prime)
        assert (src, first_five, all_six) == (82, 84, 84)
        ranks[str(prime)] = {"source": src, "plus_five": first_five,
                             "plus_six": all_six}
    d1 = minor_determinant(all_columns, source_receipt["compact_rank_witness"], 65521)
    d2 = minor_determinant(all_columns, affine_receipt["compact_augmented_witness"], 65521)
    assert d1 == source_receipt["compact_rank_witness"]["determinant_mod_65521"] == 38199
    assert d2 == affine_receipt["compact_augmented_witness"]["determinant_mod_65521"] == 37338
    result = {"schema": "direct-splitting-fourform330-theta6-selected-independent-audit-v1",
              "passed": True, "source_receipt_sha256": sha(RECEIPT),
              "affine_receipt_sha256": sha(RANK), "source_payload_sha256": sha(SOURCE),
              "affine_payload_sha256": sha(AFFINE), "source_columns": 105,
              "affine_columns": 6, "selected_scalar_rows": len(rows),
              "ranks": ranks, "source_minor_mod_65521": d1,
              "augmented_minor_mod_65521": d2,
              "scope": "Independent row-oriented rank replay of selected corrected theta6 image and affine residuals. Source covariance is separately certified; full-row rational lift, theta8, and physical head remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ranks, len(rows))


if __name__ == "__main__":
    main()
