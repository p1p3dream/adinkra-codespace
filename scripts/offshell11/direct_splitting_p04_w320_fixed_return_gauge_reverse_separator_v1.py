#!/usr/bin/env python3
"""Exact selected gauge and reverse-cross contradiction for a fixed W320 return."""

import hashlib
import itertools
import json
import math
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import (
    BASE, ROOT, gate, projected, raw_source, source_labels,
)

SCAN = BASE / "w320_projected_gauge_rank_search_32768_v1.json"
INJECTION = BASE / "w320_spatial_return_injection_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OUT = BASE / "w320_fixed_return_gauge_reverse_separator_v1.json"
BOSON = 175
CHARGE = 0


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def add(basis, row, descriptor):
    work = [Fraction(value) for value in row]
    provenance = {descriptor: Fraction(1)}
    for pivot in sorted(basis):
        if work[pivot]:
            factor = work[pivot]
            saved, saved_provenance = basis[pivot]
            work = [x - factor * y for x, y in zip(work, saved)]
            for key, value in saved_provenance.items():
                provenance[key] = provenance.get(key, 0) - factor * value
                if not provenance[key]:
                    del provenance[key]
    pivot = next((i for i, value in enumerate(work) if value), None)
    if pivot is None:
        return "dependent", provenance, work
    if pivot == 69:
        return "contradiction", provenance, work
    factor = work[pivot]
    basis[pivot] = ([value / factor for value in work],
                    {key: value / factor for key, value in provenance.items()})
    return pivot, provenance, work


def main():
    assert not OUT.exists()
    scan = json.loads(SCAN.read_text())
    injection = json.loads(INJECTION.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (scan, injection, solution))
    assert injection["rational_rank"] == 320
    labels = source_labels()
    assert len(labels) == 69 and len(scan["pivot_rows"]) == 14
    selected = {}
    basis = {}
    for index, item in enumerate(scan["pivot_rows"]):
        triple, coordinate, _, saved = item
        fresh = [projected(raw_source(label, *triple))[coordinate] for label in labels]
        assert fresh == saved
        descriptor = f"gauge:{index}"
        selected[descriptor] = fresh + [0]
        result, _, _ = add(basis, selected[descriptor], descriptor)
        assert result not in ("dependent", "contradiction")
    assert len(basis) == 14

    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    triples = list(itertools.combinations(range(11), 3))
    assert triples[BOSON - 66] == (3, 4, 5)
    with source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        start = (CHARGE * 231 + BOSON) * 352
        bf = [(index, value) for index in range(352)
              if (value := struct.unpack_from("<i", raw, offset + 4 * (start + index))[0])]
    assert bf

    def pairing(vector):
        return sum(vector[index] * value for index, value in bf)

    coefficients = {item["irrep"]: item["coefficient_matrix"]
                    for item in solution["per_irrep"]}
    reverse_rows_tested = 0
    contradiction = None
    for name, copy, count in (("form1", 0, 11), ("form1", 1, 11),
                              ("form3", 0, 165)):
        orders = gate.FORM_ORDERS
        scale = math.lcm(*(Fraction(value).denominator
                           for values in coefficients[name] for value in values))
        old_coefficients = [[int(Fraction(value) * scale) for value in values]
                            for values in coefficients[name]]
        for source_index in range(count):
            old = [0] * 352
            row = [0] * 70
            for order_index, order in enumerate(orders):
                raw_source_vector = [0] * 352
                for vector in range(11):
                    spin, sign = gate.y_word(name, source_index, order, vector)[CHARGE]
                    raw_source_vector[32 * vector + spin] += sign
                old_coefficient = old_coefficients[copy][order_index]
                if old_coefficient:
                    for i, value in enumerate(raw_source_vector):
                        if value:
                            old[i] += old_coefficient * value
                label_index = labels.index((name, copy, order_index))
                row[label_index] = scale * pairing(projected(raw_source_vector))
            row[69] = -11 * pairing(old)
            descriptor = f"reverse:{name}:{copy}:{source_index}"
            selected[descriptor] = row
            reverse_rows_tested += 1
            result, provenance, residual = add(basis, row, descriptor)
            if result == "contradiction":
                contradiction = (descriptor, provenance, residual[69])
                break
        if contradiction:
            break
    assert contradiction is not None
    descriptor, provenance, residual = contradiction
    assert descriptor == "reverse:form3:0:120"
    assert residual
    nonzero = [(key, value) for key, value in provenance.items() if value]
    assert len(nonzero) <= 19
    combined = [sum(value * selected[key][column] for key, value in nonzero)
                for column in range(70)]
    assert combined[:69] == [0] * 69 and combined[69] == residual
    assert residual != 0
    result = {
        "schema": "direct-splitting-p04-w320-fixed-return-gauge-reverse-separator-v1",
        "passed": True,
        "source_channels": 69,
        "selected_gauge_rows": 14,
        "reverse_rows_tested_through_first_contradiction": reverse_rows_tested,
        "charge_pair": [0, 0],
        "spatial_old_A3_boson": BOSON,
        "spatial_old_A3_triple": [3, 4, 5],
        "last_row": descriptor,
        "exact_variable_rank_before_last_row": len(basis),
        "exact_augmented_separator": [[key, str(value)] for key, value in nonzero],
        "separator_on_source_columns_zero": True,
        "separator_on_reverse_rhs": str(residual),
        "separator_input_rows": {key: [str(value) for value in selected[key]]
                                 for key, _ in nonzero},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SCAN, INJECTION, LAYOUT, source, SOLUTION,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "Exact contradiction between 14 selected full-gauge 11P320 M K_A rows and one-charge-pair, one-spatial-A3-output old reverse-cross equations, for all 69 raw auxiliary-to-W320 Clifford-order source channels and fixed W320-to-old-A3 return BF_old P320 at p=e0. Other W320 return maps, other new fermions, changed old/aux arrows or gauge presentations can evade. No universal irreducibility claim.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), descriptor, residual, len(nonzero))


if __name__ == "__main__":
    main()
