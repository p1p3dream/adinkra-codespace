#!/usr/bin/env python3
"""Exact selected gauge/reverse separator in the mixed W320 raw envelope."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOURCE_BASIS = BASE / "w320_mixed_constant_source_basis_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_mixed_joint_raw87_separator_v1.json"
DEN = 38720

# These are the reverse rows that independently raised the modular rank.
REVERSE = [
    ("form0", 0, 0, 14, 0),
    ("form1", 0, 1, 31, 1),
    ("form1", 0, 3, 1, 69),
    ("form1", 1, 0, 31, 63),
    ("form1", 1, 1, 31, 83),
    ("form1", 1, 3, 1, 71),
    ("form2", 0, 0, 14, 39),
    ("form2", 0, 2, 16, 40),
    ("form2", 0, 10, 17, 15),
    ("form2", 0, 11, 16, 73),
    ("form2", 1, 0, 14, 21),
    ("form2", 1, 2, 16, 67),
    ("form2", 1, 10, 17, 85),
    ("form2", 1, 11, 16, 75),
    ("hook1", 0, 0, 14, 37),
    ("hook1", 0, 1, 14, 87),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_insert(basis, row, descriptor):
    work = [Fraction(value) for value in row]
    provenance = {descriptor: Fraction(1)}
    for pivot in sorted(basis):
        if work[pivot]:
            factor = work[pivot]
            saved, saved_provenance = basis[pivot]
            work = [value - factor * old for value, old in zip(work, saved)]
            for key, value in saved_provenance.items():
                provenance[key] = provenance.get(key, 0) - factor * value
                if not provenance[key]:
                    del provenance[key]
    pivot = next((i for i, value in enumerate(work) if value), None)
    if pivot is None:
        return "dependent", provenance, Fraction(0)
    if pivot == 87:
        return "contradiction", provenance, work[87]
    factor = work[pivot]
    basis[pivot] = (
        [value / factor for value in work],
        {key: value / factor for key, value in provenance.items()},
    )
    return pivot, provenance, work[87]


def reverse_row(name, copy, j, charge, labels, old_coefficients,
                bf_nonzero, functional_nonzero):
    row = [0] * 88
    old = 0
    if name == "form0":
        raw = [0] * 352
        raw[charge] = 1
        row[0] = sum(value * raw[index] for index, value in functional_nonzero)
        for index, value in bf_nonzero:
            u, spin = divmod(index, 32)
            got, sign = product(gate.G[0], gate.G[u])[charge]
            if got == spin:
                old += old_coefficients[name][1][0] * gate.ETA[u] * sign * value
    else:
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        for q, order in enumerate(orders):
            label = (name, copy, q)
            column = labels.index(label) if label in labels else None
            coefficient = old_coefficients[name][copy][q]
            if column is None and not coefficient:
                continue
            raw = [0] * 352
            gate.accumulate_y(raw, name, j, order, charge, 1)
            if column is not None:
                row[column] = sum(value * raw[index]
                                  for index, value in functional_nonzero)
            if coefficient:
                old += coefficient * sum(value * raw[index]
                                         for index, value in bf_nonzero)
        start = 69 + 2 * LABELS.index((name, copy))
        row[start:start + 2] = response(
            constant_source(name, j, charge), (3, 4, 5), 0)
    row[-1] = -old
    return row


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    source_basis = json.loads(SOURCE_BASIS.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert preflight["passed"] and source_basis["passed"] and solution["passed"]
    assert preflight["modular_rank"] == 19
    assert source_basis["linear_outer_envelope_columns"] == 87
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from(
            "<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
            for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional = []
    for index in range(352):
        unit = [0] * 352
        unit[index] = 1
        projected_unit = projected(unit)
        functional.append(sum(value * projected_unit[j]
                              for j, value in bf_nonzero))
    functional_nonzero = [(i, value) for i, value in enumerate(functional) if value]
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    selected = {}
    modular = {}
    for index, item in enumerate(preflight["pivot_rows"]):
        key = f"seed:{index}"
        selected[key] = item["row"]
        assert insert_mod(modular, item["row"]) == item["pivot"]
    assert len(selected) == len(modular) == 19
    for name, copy, j, charge, expected_pivot in REVERSE:
        row = reverse_row(name, copy, j, charge, labels, old_coefficients,
                          bf_nonzero, functional_nonzero)
        key = f"reverse:{name}:{copy}:{j}:{charge}"
        pivot = insert_mod(modular, row)
        assert pivot == expected_pivot, (key, pivot, expected_pivot)
        selected[key] = row
    assert len(selected) == len(modular) == 35
    exact_basis = {}
    contradiction = None
    for key, row in selected.items():
        status, provenance, residual = exact_insert(exact_basis, row, key)
        assert status != "dependent"
        if status == "contradiction":
            assert key == "reverse:hook1:0:1:14"
            contradiction = (provenance, residual)
            break
    assert contradiction is not None
    provenance, residual = contradiction
    combination = [(key, value) for key, value in provenance.items() if value]
    assert all(sum(value * selected[key][column] for key, value in combination) == 0
               for column in range(87))
    assert sum(value * selected[key][87] for key, value in combination) == residual
    assert residual != 0
    result = {
        "schema": "direct-p04-w320-mixed-joint-raw87-separator-v1",
        "passed": True,
        "momentum": "e0",
        "old_spatial_A3_output": {"boson": 175, "triple": [3, 4, 5]},
        "gauge_and_added_reverse_return_charge": 0,
        "seeded_reverse_return_charges": preflight["seeded_reverse_return_charges"],
        "raw_degree_one_source_columns": 69,
        "constant_source_times_linear_return_columns": 18,
        "linear_outer_envelope_columns": 87,
        "selected_preflight_gauge_rows": 11,
        "selected_preflight_reverse_rows": 8,
        "added_reverse_rows": len(REVERSE),
        "total_selected_rows": len(selected),
        "last_row": "reverse:hook1:0:1:14",
        "last_hook1_pair": list(gate.INDEX["hook1"][1]),
        "source_rank_mod_prime_before_last": 34,
        "augmented_rank_mod_prime_after_last": 35,
        "exact_separator_on_source_columns_zero": True,
        "exact_separator_on_rhs": str(residual),
        "exact_separator_nonzero_rows": len(combination),
        "exact_separator": [[key, str(value)] for key, value in combination],
        "separator_input_rows": {key: selected[key] for key, _ in combination},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREFLIGHT, SOURCE_BASIS, SOLUTION,
                                      LAYOUT, old_source, Path(gate.__file__),
                                      Path(__file__))},
        "scope": "Exact 35-row contradiction in the 87-column linear outer envelope combining all 69 raw degree-one auxiliary-to-W320 sources and all nine constant sources times two spatially active linear returns. Fixed archived old/auxiliary arrows and gauge, one spatial old-A3 target, seeded reverse charges 0,1,21,30 and gauge/added-reverse charge 0 at p=e0. Other fermion irreps, modified arrows or gauge, nonlocal or higher-degree constructions and full irreducibility remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), residual, len(combination))


if __name__ == "__main__":
    main()
