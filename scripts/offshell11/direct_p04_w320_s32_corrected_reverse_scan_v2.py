#!/usr/bin/env python3
"""Stream corrected mixed-W320 reverse rows after the full gauge preflight."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
import direct_p04_s32_extension_separator_v1 as s32
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS
from certify_charge_channel_basis import product
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
OUT = BASE / "w320_s32_corrected_reverse_scan_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_insert(basis, original, key):
    row = [Fraction(value) for value in original]
    provenance = {key: Fraction(1)}
    for pivot in sorted(basis):
        if row[pivot]:
            factor = row[pivot]
            saved, saved_provenance = basis[pivot]
            row = [a - factor * b for a, b in zip(row, saved)]
            for descriptor, value in saved_provenance.items():
                provenance[descriptor] = provenance.get(descriptor, 0) - factor * value
                if not provenance[descriptor]:
                    del provenance[descriptor]
    pivot = next((i for i, value in enumerate(row) if value), None)
    if pivot is None:
        return "dependent", provenance, Fraction(0)
    if pivot == len(row) - 1:
        return "contradiction", provenance, row[-1]
    factor = row[pivot]
    basis[pivot] = ([value / factor for value in row],
                    {descriptor: value / factor for descriptor, value in provenance.items()})
    return pivot, provenance, row[-1]


def s32_columns():
    columns = []
    for name in ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            orders = (("p",),) if name == "form0" else tuple(itertools.permutations(
                ("A", "p") if name.startswith("form") else
                ("a", "b", "p") if name == "hook1" else ("A", "i", "p")))
            columns.extend((name, copy, order, False) for order in orders)
            if name.startswith("form"):
                columns.append((name, copy, () if name == "form0" else ("A",), True))
    assert len(columns) == 38
    return columns


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(old.SOLUTION.read_text())
    assert preflight["passed"] and solution["passed"]
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(old.LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, v) for i, v in enumerate(bf) if v]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * old.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    columns = s32_columns()
    return0 = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    return1 = product(gate.C, gate.word(gate.G, (0, 3, 4, 5)))

    def physical_response(name, index, charge, return_charge, order, return_map):
        value = s32.response(name, index, charge, return_charge, order, return_map)
        if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
            swapped = tuple("b" if label == "a" else
                            "a" if label == "b" else label for label in order)
            value += s32.response(name, index, charge, return_charge,
                                  swapped, return_map)
        return value

    def expand(key, row):
        extra = []
        if key.startswith("seed:"):
            seed = preflight["pivot_rows"][int(key.split(":")[1])]
            for name, copy, order, linear in columns:
                return_map = return1 if linear else return0
                if seed["kind"] == "reverse":
                    if name == "form3" and copy == seed["copy"]:
                        index = gate.INDEX[name].index(tuple(seed["auxiliary_input_triple"]))
                        value = physical_response(name, index, seed["source_charge"],
                                                  seed["return_charge"], order,
                                                  return_map)
                    else:
                        value = 0
                elif name == "form0":
                    value = 0
                else:
                    value = sum(source_value * physical_response(
                        name, index, seed["source_charge"], 0, order, return_map)
                        for source_copy, index, source_value in gate.sources(
                            name, seed["old_gauge_spinor"], seed["old_auxiliary_charge"])
                        if source_copy == copy)
                extra.append(value)
        else:
            _, row_name, row_copy, index, charge = key.split(":")
            for name, copy, order, linear in columns:
                extra.append(physical_response(
                    name, int(index), int(charge), 0, order,
                    return1 if linear else return0)
                    if name == row_name and copy == int(row_copy) else 0)
        return row[:87] + extra + [row[-1]]

    basis, augmented_basis = {}, {}
    selected = []
    for i, item in enumerate(preflight["pivot_rows"]):
        key = f"seed:{i}"
        row = expand(key, item["row"])
        assert insert_mod(basis, row[:-1]) is not None
        assert insert_mod(augmented_basis, row) is not None
        selected.append((key, row))
    assert len(basis) == 19
    checked = 0
    contradiction = None
    types = ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3")
    for name in types:
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            for j in range(1 if name == "form0" else len(gate.INDEX[name])):
                for charge in range(32):
                    key = f"reverse:{name}:{copy}:{j}:{charge}"
                    row = expand(key, old.reverse_row(
                        name, copy, j, charge, labels, coefficients,
                        bf_nonzero, functional_nonzero))
                    checked += 1
                    pivot = insert_mod(basis, row[:-1])
                    augmented_pivot = insert_mod(augmented_basis, row)
                    if pivot is not None:
                        assert augmented_pivot is not None
                        selected.append((key, row))
                        if len(basis) % 10 == 0:
                            print("source rank", len(basis), "checked", checked,
                                  "last", key, flush=True)
                    elif augmented_pivot is not None:
                        exact_basis = {}
                        for selected_key, selected_row in selected:
                            status, _, _ = exact_insert(
                                exact_basis, selected_row, selected_key)
                            assert status != "contradiction"
                        status, provenance, residual = exact_insert(
                            exact_basis, row, key)
                        if status == "contradiction":
                            contradiction = (key, row, provenance, residual)
                            break
                        assert status == "dependent", (key, status)
                if contradiction:
                    break
            if contradiction:
                break
        if contradiction:
            break
    result = {
        "schema": "direct-p04-w320-s32-corrected-reverse-scan-v2",
        "passed": True,
        "reverse_rows_checked": checked,
        "types_scanned": list(types),
        "selected_source_rank_mod_prime": len(basis),
        "raw_source_columns": 125,
        "contradiction_found": contradiction is not None,
        "selected_row_count_before_contradiction": len(selected),
        "selected_rows": [[key, row] for key, row in selected],
        "contradiction": None if contradiction is None else {
            "key": contradiction[0],
            "row": contradiction[1],
            "exact_separator": [[key, str(value)] for key, value in
                                contradiction[2].items() if value],
            "exact_rhs": str(contradiction[3]),
        },
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (PREFLIGHT, old.SOLUTION, old.LAYOUT, source,
                         Path(old.__file__), Path(s32.__file__), Path(__file__))
        },
        "scope": "Corrected old-gauge preflight plus streamed reverse rows at charge0, old A3 output 175, p=e0, in a 125-column W320 plus raw S32 linear outer envelope. Hook1 S32 columns include both ordered orientations off diagonal and one on the diagonal. This is still a linear outer envelope, not a factorized construction.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, len(basis), result["contradiction"] and
          (result["contradiction"]["key"], result["contradiction"]["exact_rhs"]))


if __name__ == "__main__":
    main()
