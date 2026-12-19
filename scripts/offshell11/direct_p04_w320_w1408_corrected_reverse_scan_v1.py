#!/usr/bin/env python3
"""Stream reverse rows in the corrected W320 plus W1408 119-column envelope."""

import argparse
import functools
import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

import direct_p04_w1408_full_raw648_separator_v1 as w1408
import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from direct_p04_w320_s32_corrected_reverse_scan_v2 import exact_insert
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, source_labels
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SELECTED = BASE / "w320_w1408_corrected_selected_basis_v1.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
PRIME = 1000000007


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@functools.lru_cache(maxsize=None)
def inverse(value):
    return pow(value, -1, PRIME)


def insert_mod(basis, original):
    row = {i: (value.numerator * inverse(value.denominator)) % PRIME
           for i, value in enumerate(original) if value}
    while row:
        pivot = min(row)
        if pivot not in basis:
            factor = inverse(row[pivot])
            basis[pivot] = {i: value * factor % PRIME for i, value in row.items()}
            return pivot
        factor = row.pop(pivot)
        for i, value in basis[pivot].items():
            if i != pivot:
                updated = (row.get(i, 0) - factor * value) % PRIME
                if updated:
                    row[i] = updated
                else:
                    row.pop(i, None)
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-reverse-rows", type=int, default=94368)
    args = parser.parse_args()
    assert 1 <= args.max_reverse_rows <= 94368
    out = BASE / f"w320_w1408_corrected_reverse_scan_{args.max_reverse_rows}_v1.json"
    assert not out.exists()
    selected_receipt = json.loads(SELECTED.read_text())
    span = json.loads(SPAN.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (selected_receipt, span, solution))
    columns = basis_columns(span)
    labels = source_labels()
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * old.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    selected = [(key, [Fraction(value) for value in row])
                for key, row in selected_receipt["selected_row_matrix"]]
    assert len(selected) == 38
    source_basis, augmented_basis = {}, {}
    for key, row in selected:
        assert insert_mod(source_basis, row[:-1]) is not None, key
        assert insert_mod(augmented_basis, row) is not None, key
    checked = 0
    contradiction = None
    for name in ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            for index in range(1 if name == "form0" else len(gate.INDEX[name])):
                for charge in range(32):
                    if checked >= args.max_reverse_rows:
                        break
                    key = f"reverse:{name}:{copy}:{index}:{charge}"
                    w320_row = old.reverse_row(name, copy, index, charge,
                                               labels, old_coefficients,
                                               bf_nonzero, functional_nonzero)
                    terms = [(index, charge, 0, Fraction(1))]
                    w1408_cells = [
                        w1408.dual_response(name, terms, order, mode)
                        if source_name == name and source_copy == copy else Fraction(0)
                        for source_name, source_copy, order, mode in columns
                    ]
                    row = ([Fraction(value) for value in w320_row[:87]] +
                           w1408_cells + [Fraction(w320_row[-1])])
                    checked += 1
                    pivot = insert_mod(source_basis, row[:-1])
                    augmented_pivot = insert_mod(augmented_basis, row)
                    if pivot is not None:
                        assert augmented_pivot is not None
                        selected.append((key, row))
                        if len(source_basis) % 10 == 0:
                            print("rank", len(source_basis), "reverse", checked,
                                  key, flush=True)
                    elif augmented_pivot is not None:
                        exact_basis = {}
                        for selected_key, selected_row in selected:
                            status, _, _ = exact_insert(exact_basis, selected_row,
                                                        selected_key)
                            assert status != "contradiction", selected_key
                        status, provenance, residual = exact_insert(exact_basis,
                                                                    row, key)
                        assert status == "contradiction", (key, status)
                        contradiction = {
                            "row": key, "rhs": str(residual),
                            "separator": [[descriptor, str(value)]
                                          for descriptor, value in provenance.items()
                                          if value],
                            "row_values": [str(value) for value in row],
                        }
                        break
                if contradiction or checked >= args.max_reverse_rows:
                    break
            if contradiction or checked >= args.max_reverse_rows:
                break
        if contradiction or checked >= args.max_reverse_rows:
            break
    report = {
        "schema": "direct-p04-w320-w1408-corrected-reverse-scan-v1",
        "passed": True,
        "reverse_rows_checked": checked,
        "selected_source_rank_mod_prime": len(source_basis),
        "selected_augmented_rank_mod_prime": len(augmented_basis),
        "selected_pivot_rows": [[key, [str(value) for value in row]]
                                for key, row in selected],
        "contradiction": contradiction,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SELECTED, SPAN, SOLUTION, LAYOUT, source,
                         Path(w1408.__file__), Path(old.__file__), Path(__file__))
        },
        "scope": "Corrected W320 plus complete 32-channel W1408 first-jet linear outer envelope on selected reverse rows at one old-A3 output. Gauge rows and factorization remain separate.",
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(out), checked, len(source_basis), len(augmented_basis),
          contradiction and (contradiction["row"], contradiction["rhs"]))


if __name__ == "__main__":
    main()
