#!/usr/bin/env python3
"""Rebuild the eight selected mixed W320 gauge rows from archived source maps."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_mixed_joint_raw87_separator_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_mixed_joint_gauge_rows_replay_v1.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert producer["passed"] and preflight["passed"] and solution["passed"]
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
              offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
              for index in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        projected_unit = projected(unit)
        functional.append(sum(value * projected_unit[j]
                              for j, value in bf_nonzero))
    active_functional = [(i, value) for i, value in enumerate(functional) if value]
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    rows = []
    for descriptor, _ in producer["exact_separator"]:
        if not descriptor.startswith("seed:"):
            continue
        seed = preflight["pivot_rows"][int(descriptor.split(":")[1])]
        if seed["kind"] != "gauge":
            continue
        alpha = seed["source_charge"]
        beta = seed["old_auxiliary_charge"]
        epsilon = seed["old_gauge_spinor"]
        assert gate.form_pair((0,), epsilon)[0] != beta
        row = [0] * 88
        for q, label in enumerate(labels):
            source = raw_source(label, alpha, beta, epsilon)
            row[q] = sum(value * source[i] for i, value in active_functional)
        old = 0
        for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
            terms = gate.sources(name, epsilon, beta)
            orders = (gate.FORM_ORDERS if name.startswith("form") else
                      gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
            for copy, index, source_value in terms:
                for q, order in enumerate(orders):
                    coefficient = old_coefficients[name][copy][q]
                    if not coefficient:
                        continue
                    for target_index, bf_value in bf_nonzero:
                        u, spin = divmod(target_index, 32)
                        got, sign = gate.y_word(name, index, order, u)[alpha]
                        if got == spin:
                            old += source_value * coefficient * sign * bf_value
            for copy in (0, 1) if name.startswith("form") else (0,):
                start = 69 + 2 * LABELS.index((name, copy))
                for source_copy, index, source_value in terms:
                    if source_copy == copy:
                        pair = response(constant_source(name, index, alpha),
                                        (3, 4, 5), 0)
                        row[start] += source_value * pair[0]
                        row[start + 1] += source_value * pair[1]
        row[-1] = -old
        assert row == producer["separator_input_rows"][descriptor]
        assert row == seed["row"]
        rows.append({"descriptor": descriptor, "charge_tuple": [alpha, beta, epsilon],
                     "row_sha256": hashlib.sha256(
                         json.dumps(row, separators=(",", ":")).encode()).hexdigest(),
                     "nonzero_source_cells": sum(value != 0 for value in row[:87]),
                     "rhs": row[87]})
    assert len(rows) == 8
    result = {
        "schema": "direct-p04-w320-mixed-joint-gauge-rows-replay-v1",
        "passed": True,
        "selected_gauge_rows_rebuilt": len(rows),
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, PREFLIGHT, SOLUTION, LAYOUT,
                                      old_source, Path(gate.__file__), Path(__file__))},
        "scope": "Full 87-column replay of the eight gauge rows in the exact separator from pinned source routines and archived BF bytes. This is a separate assembly, not an independent implementation of all underlying Clifford and hook primitives.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(rows))


if __name__ == "__main__":
    main()
