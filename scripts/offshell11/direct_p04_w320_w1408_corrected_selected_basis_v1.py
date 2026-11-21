#!/usr/bin/env python3
"""Join the corrected W320 selected rows to a complete 32-channel W1408 basis."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_p04_w1408_full_raw648_separator_v1 as w1408
from direct_p04_w320_s32_corrected_reverse_scan_v2 import exact_insert

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
W320 = BASE / "w320_corrected_reverse_all_six_scan_v3.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
OUT = BASE / "w320_w1408_corrected_selected_basis_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def basis_columns(span):
    columns = []
    minors = span["per_type_exact_minors"]
    for name, (constant, linear) in w1408.COUNTS.items():
        copies = (0, 1) if name.startswith("form") else (0,)
        for copy in copies:
            if linear:
                entry = minors[f"{name}:degree1"]
                assert len(entry["pivot_columns"]) == linear
                columns.extend((name, copy,
                                tuple(entry["raw_orders"][index]), 0)
                               for index in entry["pivot_columns"])
            if constant:
                entry = minors[f"{name}:degree0"]
                assert len(entry["pivot_columns"]) == constant
                for index in entry["pivot_columns"]:
                    order = tuple(entry["raw_orders"][index])
                    columns.extend((name, copy, order, mode) for mode in (1, 2))
    assert len(columns) == 32
    return columns


def rank_mod(rows, prime):
    basis = {}
    for original in rows:
        row = {i: (value.numerator * pow(value.denominator, -1, prime)) % prime
               for i, value in enumerate(original) if value}
        while row:
            pivot = min(row)
            if pivot not in basis:
                inverse = pow(row[pivot], -1, prime)
                basis[pivot] = {i: value * inverse % prime for i, value in row.items()}
                break
            factor = row.pop(pivot)
            for i, value in basis[pivot].items():
                if i != pivot:
                    updated = (row.get(i, 0) - factor * value) % prime
                    if updated:
                        row[i] = updated
                    else:
                        row.pop(i, None)
    return len(basis)


def main():
    assert not OUT.exists()
    w320 = json.loads(W320.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    span = json.loads(SPAN.read_text())
    assert all(item["passed"] for item in (w320, preflight, span))
    assert w320["contradiction_found"]
    columns = basis_columns(span)
    selected = [(key, row) for key, row in w320["selected_rows"]]
    selected.append((w320["contradiction"]["key"],
                     w320["contradiction"]["row"]))
    assert len(selected) == 38
    rows = []
    for row_number, (key, old_row) in enumerate(selected):
        sparse_cache = {}
        new = []
        for name, copy, order, mode in columns:
            group = (name, copy)
            if group not in sparse_cache:
                sparse_cache[group] = w1408.sparse_input(
                    name, copy, [(key, Fraction(1))], preflight)
            new.append(w1408.dual_response(
                name, sparse_cache[group], order, mode))
        row = ([Fraction(value) for value in old_row[:87]] + new +
               [Fraction(old_row[-1])])
        assert len(row) == 120
        rows.append((key, row))
        if row_number % 10 == 9:
            print("rows", row_number + 1, flush=True)
    source = [row[:-1] for _, row in rows]
    augmented = [row for _, row in rows]
    modular = {}
    for prime in (1000000007, 1000000009, 998244353):
        modular[str(prime)] = [rank_mod(source, prime), rank_mod(augmented, prime)]
    exact_basis = {}
    contradiction = None
    for key, row in rows:
        status, provenance, residual = exact_insert(exact_basis, row, key)
        if status == "contradiction":
            contradiction = {"row": key, "rhs": str(residual),
                             "separator": [[descriptor, str(value)]
                                           for descriptor, value in provenance.items()
                                           if value]}
            break
    report = {
        "schema": "direct-p04-w320-w1408-corrected-selected-basis-v1",
        "passed": True,
        "selected_rows": len(rows),
        "W320_columns": 87,
        "W1408_equivariant_basis_columns": len(columns),
        "W1408_basis": [[name, copy, list(order), mode]
                         for name, copy, order, mode in columns],
        "source_augmented_ranks_three_primes": modular,
        "exact_source_rank_until_contradiction": len(exact_basis),
        "contradiction": contradiction,
        "selected_row_matrix": [[key, [str(value) for value in row]]
                                for key, row in rows],
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (W320, PREFLIGHT, SPAN, Path(w1408.__file__), Path(__file__))
        },
        "scope": "Complete 32-channel W1408 equivariant first-jet basis joined to the 38 corrected W320-selected rows. This is a finite necessary-row test, not a full gauge/reverse scan or a factorized construction.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), modular, contradiction and contradiction["rhs"])


if __name__ == "__main__":
    main()
