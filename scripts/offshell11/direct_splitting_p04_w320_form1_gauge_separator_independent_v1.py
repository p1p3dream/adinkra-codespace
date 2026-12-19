#!/usr/bin/env python3
"""Independent projected-gamma replay of the form1-only W320 separator rows."""

from fractions import Fraction
import hashlib
import json
import mmap
from pathlib import Path
import struct

import p04_aux_form_degree01_screen as form
import p04_aux_mixed_y_gauge_gate as gate


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_full_form1_gauge_separator_v2.json"
REVERSE = BASE / "w320_reverse_spatial_full_v2.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_full_form1_gauge_separator_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(order, axis, charge):
    index = gate.INDEX["form1"].index((axis,))
    raw = [[Fraction(0) for _ in range(32)] for _ in range(11)]
    for u in range(11):
        spin, sign = gate.y_word("form1", index, gate.FORM_ORDERS[order], u)[charge]
        raw[u][spin] += sign
    trace = [Fraction(0) for _ in range(32)]
    for u in range(11):
        for s, value in enumerate(raw[u]):
            if value:
                target, sign = gate.G[u][s]
                trace[target] += sign * value
    result = [[Fraction(value) for value in row] for row in raw]
    for u in range(11):
        for s, value in enumerate(trace):
            if value:
                target, sign = gate.G[u][s]
                result[u][target] -= Fraction(gate.ETA[u] * sign, 11) * value
    return result


def main():
    assert not OUT.exists()
    producer, reverse_receipt = [json.loads(path.read_text()) for path in (PRODUCER, REVERSE)]
    assert producer["passed"] and reverse_receipt["passed"]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    archive = ROOT / layout["path"]
    assert sha(archive) == layout["sha256"]
    offset = next(array["offset"] for array in layout["arrays"] if array["name"] == "BF")
    _, charge = form.gamma_data()
    form.RANK = 1
    form.TRIPLES = [(j,) for j in range(11)]
    inherited = [(j, value) for j, beta, value in form.source_coefficients(charge, gate.G, 1, 0, 0)
                 if beta == 0]
    assert inherited == [(10, 1)]
    gauge, reverse = [], []
    with archive.open("rb") as file, mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ) as blob:
        def bf(charge, boson, vector, spin):
            index = ((charge * 231 + boson) * 352 + 32 * vector + spin)
            return struct.unpack_from("<i", blob, offset + 4 * index)[0]
        for order in range(6):
            gauge_source = source(order, 10, 0)
            gauge.append(sum(bf(2, 152, vector, spin) * gauge_source[vector][spin]
                             for vector in range(11) for spin in range(32)))
            reverse_source = source(order, 2, 0)
            reverse.append(2 * sum(bf(0, 175, vector, spin) * reverse_source[vector][spin]
                                   for vector in range(11) for spin in range(32)))
    assert gauge == [Fraction(12, 11), Fraction(-6, 11), Fraction(-12, 11),
                     Fraction(6, 11), 0, 0]
    assert reverse == [-2 * value for value in gauge]
    assert [str(value) for value in gauge] == producer["gauge_return_six_order_row"]
    assert [str(value) for value in reverse] == producer["reverse_six_order_row"]
    assert Fraction(producer["old_reverse_value"]) == Fraction(-81, 5)
    assert reverse_receipt["first_nonzero_scaled_cell"] == [0, 0, 2, 175, [0, -78408, -24]]
    mutation = reverse[:]
    mutation[0] += 1
    assert mutation != [-2 * value for value in gauge]
    receipt = {
        "schema": "direct-splitting-p04-w320-full-form1-gauge-separator-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, REVERSE, LAYOUT, archive)},
        "gauge_input_form1_copy1_axis10": 1,
        "gauge_six_order_row": [str(value) for value in gauge],
        "symmetric_reverse_six_order_row": [str(value) for value in reverse],
        "reverse_equals_minus_two_gauge": True,
        "old_reverse_value": "-81/5",
        "mutation_breaks_relation": True,
        "scope": "Independent six-order projected-gamma and archived BF replay for the selected form1-source-only W320 gauge-return separator. Other auxiliary sources, returns, gauge maps and closure are open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
