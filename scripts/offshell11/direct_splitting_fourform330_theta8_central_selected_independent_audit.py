#!/usr/bin/env python3
"""Independent sparse central theta-eight selected-rank and kernel replay."""
from __future__ import annotations

import gzip
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta8_leading_central_rank.json"
KERNEL = BASE / "theta8_leading_selected_kernel_n180.json"
OUT = BASE / "theta8_leading_central_selected_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(columns, prime):
    pivots = {}
    for column in columns:
        reduced = {row: value % prime for row, value in column.items() if value % prime}
        while reduced:
            pivot = min(reduced)
            if pivot not in pivots:
                scale = pow(reduced[pivot], -1, prime)
                pivots[pivot] = {row: value * scale % prime for row, value in reduced.items()}
                break
            scale = reduced[pivot]
            basis = pivots[pivot]
            for row, value in basis.items():
                updated = (reduced.get(row, 0) - scale * value) % prime
                if updated:
                    reduced[row] = updated
                else:
                    reduced.pop(row, None)
    return len(pivots)


def main():
    primary = json.loads(PRIMARY.read_text())
    kernel = json.loads(KERNEL.read_text())
    assert primary["passed"] and kernel["passed"]
    columns = {}
    bindings = [PRIMARY, KERNEL]
    duplicates = 0
    for receipt_path in sorted(BASE.glob("theta8_*selected_symbol_k*.json")):
        receipt = json.loads(receipt_path.read_text())
        if not receipt.get("passed") or receipt.get("selected_rows") != 4000 or receipt["k"] not in (3, 4, 5):
            continue
        l_path = BASE / (receipt_path.stem.replace("selected_symbol", "l_probe") + ".json")
        if not l_path.exists():
            continue
        l_receipt = json.loads(l_path.read_text())
        assert l_receipt["passed"] and l_receipt["coordinate_masks"] == [516096, 1468416]
        payload = ROOT / receipt["payload"]
        assert sha(payload) == receipt["payload_sha256"]
        with gzip.open(payload, "rt") as stream:
            block = json.load(stream)["columns"]
        assert len(block) == len(l_receipt["coordinate_values"])
        for item, values in zip(block, l_receipt["coordinate_values"]):
            key = (item["k"], item["branch"], item["copy"])
            sparse = {}
            for row, real, imag in item["rows"]:
                if real[0]:
                    sparse[2 * row] = Fraction(*real)
                if imag[0]:
                    sparse[2 * row + 1] = Fraction(*imag)
            scalar = tuple(Fraction(*value[0]) for value in values)
            assert all(value[1][0] == 0 for value in values)
            candidate = (sparse, scalar)
            if key in columns:
                assert columns[key] == candidate
                duplicates += 1
            else:
                columns[key] = candidate
        bindings.extend((receipt_path, payload, l_path))
    assert len(columns) == 180
    assert duplicates == 24
    counts = Counter((key[0], key[1]) for key in columns)
    assert {f"{k}:{v}": n for (k, v), n in sorted(counts.items())} == primary["coverage"]
    order = sorted(columns)
    assert [list(key) for key in order] == primary["column_labels"]
    symbol = [columns[key][0] for key in order]
    ranks = {}
    for prime in (65521, 65537):
        mod_columns = [{row: value.numerator * pow(value.denominator, -1, prime) % prime
                        for row, value in column.items()} for column in symbol]
        rank = rank_mod(mod_columns, prime)
        augmented = []
        for key, column in zip(order, mod_columns):
            new = dict(column)
            for j, value in enumerate(columns[key][1]):
                if value:
                    new[8000 + j] = value.numerator * pow(value.denominator, -1, prime) % prime
            augmented.append(new)
        rank_augmented = rank_mod(augmented, prime)
        assert (rank, rank_augmented) == (64, 66)
        ranks[str(prime)] = {"selected_symbol": rank, "with_two_scalar_rows": rank_augmented}

    witnesses = []
    for witness in kernel["exact_scalar_positive_selected_kernel_witnesses"]:
        coefficients = {(k, label, copy): value for k, label, copy, value in witness["coefficients"]}
        assert len(coefficients) == witness["support"] == 49
        total = defaultdict(Fraction)
        scalar = [Fraction(0), Fraction(0)]
        for key, coefficient in coefficients.items():
            assert key in columns
            for row, value in columns[key][0].items():
                total[row] += coefficient * value
            for j, value in enumerate(columns[key][1]):
                scalar[j] += coefficient * value
        assert not any(total.values())
        assert scalar == [Fraction(*value) for value in witness["scalar_coordinates"]]
        witnesses.append({"support": len(coefficients),
                          "all_8000_selected_rows_zero": True,
                          "scalar_coordinates": [str(value) for value in scalar]})
    determinant = (Fraction(witnesses[0]["scalar_coordinates"][0]) * Fraction(witnesses[1]["scalar_coordinates"][1])
                   - Fraction(witnesses[0]["scalar_coordinates"][1]) * Fraction(witnesses[1]["scalar_coordinates"][0]))
    assert determinant == Fraction(*kernel["scalar_coordinate_determinant"])
    assert determinant == -5024518389931689639936000000
    report = {
        "schema": "direct-splitting-fourform330-theta8-central-selected-independent-audit-v1",
        "passed": True,
        "source_columns": len(order),
        "duplicate_payload_matches": duplicates,
        "modular_ranks": ranks,
        "exact_selected_kernel_witnesses": witnesses,
        "scalar_coordinate_determinant": str(determinant),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        "scope": "Independent sparse selected-payload rank at two primes and exact 49-term relation replay on all 8,000 selected real/imaginary rows. Original-transport source actions, full P320 symbol, outer radial sectors, and momentum lift are not certified by this receipt.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
