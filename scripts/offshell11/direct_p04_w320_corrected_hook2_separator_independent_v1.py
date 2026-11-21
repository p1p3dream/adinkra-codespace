#!/usr/bin/env python3
"""Independently replay the decisive corrected hook2 reverse row and dual."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, source_labels
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_corrected_reverse_all_six_scan_v3.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_corrected_hook2_separator_independent_v1.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(rows, prime):
    basis = {}
    for original in rows:
        row = [value % prime for value in original]
        for pivot in sorted(basis):
            if row[pivot]:
                factor = row[pivot]
                row = [(a - factor * b) % prime for a, b in zip(row, basis[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inv = pow(row[pivot], -1, prime)
            basis[pivot] = [value * inv % prime for value in row]
    return len(basis)


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert producer["passed"] and producer["contradiction_found"]
    assert preflight["passed"] and solution["passed"]
    result = producer["contradiction"]
    assert result["key"] == "reverse:hook2:0:10:0"
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    active_bf = [(i, value) for i, value in enumerate(bf) if value]
    assert len(active_bf) == 3
    functional = [0] * 352
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        transformed = projected(unit)
        functional[i] = sum(value * transformed[j] for j, value in active_bf)
    coefficients = next(item for item in solution["per_irrep"] if item["irrep"] == "hook2")
    old_coefficients = [int(Fraction(v) * DEN) for v in coefficients["coefficient_matrix"][0]]
    row = [0] * 88
    old_path = 0
    index = 10
    charge = 0
    for q, order in enumerate(gate.HOOK_ORDERS):
        direct = [0] * 352
        for u in range(11):
            spin, sign = gate.y_word("hook2", index, order, u)[charge]
            direct[u * 32 + spin] += sign
        row[labels.index(("hook2", 0, q))] = sum(
            value * direct[i] for i, value in enumerate(functional) if value)
        old_path += old_coefficients[q] * sum(
            value * direct[i] for i, value in active_bf)
    start = 69 + 2 * LABELS.index(("hook2", 0))
    row[start:start + 2] = response(constant_source("hook2", index, charge),
                                     (3, 4, 5), 0)
    row[-1] = -old_path
    assert row == result["row"]
    selected = {key: values for key, values in producer["selected_rows"]}
    selected[result["key"]] = row
    dual = [(key, Fraction(value)) for key, value in result["exact_separator"]]
    source_dual = [sum(weight * selected[key][i] for key, weight in dual)
                   for i in range(87)]
    rhs_dual = sum(weight * selected[key][-1] for key, weight in dual)
    assert all(value == 0 for value in source_dual)
    assert rhs_dual == Fraction(result["exact_rhs"]) != 0
    rows = [values for _, values in producer["selected_rows"]]
    rows.append(row)
    ranks = {}
    for prime in (1000000007, 1000000009, 998244353):
        source_rank = rank_mod([item[:87] for item in rows], prime)
        augmented_rank = rank_mod(rows, prime)
        assert (source_rank, augmented_rank) == (37, 38)
        ranks[str(prime)] = [source_rank, augmented_rank]
    receipt = {
        "schema": "direct-p04-w320-corrected-hook2-separator-independent-v1",
        "passed": True,
        "decisive_row": result["key"],
        "decisive_hook2_basis_index": list(gate.INDEX["hook2"][index]),
        "direct_pinned_gamma_bf_row_match": True,
        "exact_source_dual_zero_columns": len(source_dual),
        "exact_rhs_dual": str(rhs_dual),
        "source_augmented_ranks_three_primes": ranks,
        "one_cell_rhs_mutation_response": str(rhs_dual + 1),
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (PRODUCER, PREFLIGHT, SOLUTION, LAYOUT, old_source,
                         Path(gate.__file__), Path(__file__))
        },
        "scope": "Independent direct y_word replay of the decisive hook2 reverse row, exact dual algebra and three-prime rank checks. Other selected rows inherit the corrected preflight and archived reverse producer; this does not prove irreducibility or exclude extra fermion channels.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rhs_dual, ranks)


if __name__ == "__main__":
    main()
