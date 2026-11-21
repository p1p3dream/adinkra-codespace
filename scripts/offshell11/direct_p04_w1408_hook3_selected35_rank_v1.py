#!/usr/bin/env python3
"""Exact-rank lift of the archived 35-row gate by one W1408 hook3 column."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_hook3_separator_escape_v1 import source
from direct_p04_w320_mixed_joint_raw87_separator_v1 import DEN, REVERSE, reverse_row
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, source_labels,
)
from p04_new_fermion1408_threeform_curvature import return_form3
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
ESCAPE = BASE / "w1408_hook3_separator_escape_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w1408_hook3_selected35_rank_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def new_gauge_value(seed):
    result = Fraction(0)
    for copy, index, coefficient in gate.sources(
            "hook3", seed["old_gauge_spinor"], seed["old_auxiliary_charge"]):
        assert copy == 0
        result -= coefficient * return_form3(
            source(index, seed["source_charge"]), 0).get((3, 4, 5), 0)
    return result


def rank_mod(rows, width, prime):
    basis = {}
    for row in rows:
        values = row[:width]
        denominator = values[87].denominator if width >= 88 else 1
        integral = [int(value * denominator) for value in values]
        assert all(Fraction(value) * denominator == integer
                   for value, integer in zip(values, integral))
        work = {index: value % prime for index, value in enumerate(integral)
                if value % prime}
        while work:
            pivot = min(work)
            if pivot not in basis:
                inverse = pow(work[pivot], -1, prime)
                basis[pivot] = {index: value * inverse % prime
                                for index, value in work.items()}
                break
            factor = work.pop(pivot)
            for index, value in basis[pivot].items():
                if index == pivot:
                    continue
                updated = (work.get(index, 0) - factor * value) % prime
                if updated:
                    work[index] = updated
                else:
                    work.pop(index, None)
    return len(basis)


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    separator = json.loads(SEPARATOR.read_text())
    escape = json.loads(ESCAPE.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (preflight, separator, escape, solution))
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    archived = ROOT / layout["path"]
    assert sha(archived) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"]
                  if item["name"] == "BF")
    with archived.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from(
            "<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
            for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional_nonzero = []
    for index in range(352):
        unit = [0] * 352
        unit[index] = 1
        image = projected(unit)
        value = sum(coefficient * image[target]
                    for target, coefficient in bf_nonzero)
        if value:
            functional_nonzero.append((index, value))
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                        for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    rows = []
    for seed in preflight["pivot_rows"]:
        value = new_gauge_value(seed) if seed["kind"] == "gauge" else 0
        old = seed["row"]
        rows.append(old[:87] + [value, old[87]])
    assert len(rows) == 19
    for name, copy, index, charge, _ in REVERSE:
        old = reverse_row(name, copy, index, charge, source_labels(),
                          coefficients, bf_nonzero, functional_nonzero)
        rows.append(old[:87] + [0, old[87]])
    assert len(rows) == 35 and all(len(row) == 89 for row in rows)
    ranks = {}
    for prime in (1000000007, 1000000009, 65521):
        ranks[str(prime)] = {
            "W320_source": rank_mod(rows, 87, prime),
            "W320_plus_one_W1408_source": rank_mod(rows, 88, prime),
            "augmented": rank_mod(rows, 89, prime),
        }
        assert list(ranks[str(prime)].values()) == [34, 35, 35]
    # Full row rank 35 modulo one prime certifies full row rank over Q.
    # Thus every 35-vector RHS is attained in this relaxed linear envelope.
    report = {
        "schema": "direct-p04-w1408-hook3-selected35-rank-v1",
        "passed": True,
        "selected_rows": 35,
        "W320_columns": 87,
        "added_W1408_hook3_columns": 1,
        "three_prime_ranks": ranks,
        "rational_source_row_rank": 35,
        "selected35_linear_outer_envelope_consistent": True,
        "new_column_nonzero_selected_rows": sum(bool(row[87]) for row in rows),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREFLIGHT, SEPARATOR, ESCAPE, SOLUTION,
                                      LAYOUT, archived, Path(gate.__file__),
                                      Path(__file__))},
        "scope": "The previous 35 selected gauge/reverse equations become surjective over Q after adding one covariant W1408 hook3 source-return column to the 87-column W320 linear outer envelope. This is an existence statement only for this finite row selection and relaxed independent product coefficients, not full gauge/reverse compatibility, factorized arrows, closure or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), ranks)


if __name__ == "__main__":
    main()
