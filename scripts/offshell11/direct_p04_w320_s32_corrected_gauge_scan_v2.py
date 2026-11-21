#!/usr/bin/env python3
"""Stream the corrected gauge rows against the selected W320+S32 reverse basis."""

import functools
import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response as w320_return
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, raw_source, source_labels,
)
import direct_p04_s32_extension_separator_v1 as s32
from direct_p04_w320_s32_corrected_reverse_scan_v2 import exact_insert, s32_columns
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
REVERSE_SCAN = BASE / "w320_s32_corrected_reverse_scan_v2.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_s32_corrected_full_gauge_scan_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    reverse = json.loads(REVERSE_SCAN.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert reverse["passed"] and preflight["passed"] and solution["passed"]
    assert reverse["reverse_rows_checked"] == 94368
    labels = source_labels()
    columns = s32_columns()
    assert len(labels) == 69 and len(columns) == 38
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))
    s32_return0 = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    s32_return1 = product(gate.C, gate.word(gate.G, (0, 3, 4, 5)))
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * gate.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }

    @functools.lru_cache(maxsize=None)
    def archived_old_return(name, copy, index, charge):
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        total = 0
        for q, order in enumerate(orders):
            coefficient = old_coefficients[name][copy][q]
            if not coefficient:
                continue
            full = [0] * 352
            gate.accumulate_y(full, name, index, order, charge, coefficient)
            total += sum(value * full[i] for i, value in bf_nonzero)
        return total

    @functools.lru_cache(maxsize=None)
    def w320_constant(name, index, charge):
        return w320_return(constant_source(name, index, charge), (3, 4, 5), 0)

    def physical_response(name, index, charge, return_charge, order, return_map):
        value = s32.response(name, index, charge, return_charge, order, return_map)
        if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
            swapped = tuple("b" if label == "a" else
                            "a" if label == "b" else label for label in order)
            value += s32.response(name, index, charge, return_charge,
                                  swapped, return_map)
        return value

    selected = [(key, row) for key, row in reverse["selected_rows"]]
    assert len(selected) == 47
    basis, augmented = {}, {}
    for key, row in selected:
        assert len(row) == 126
        assert insert_mod(basis, row[:-1]) is not None, key
        assert insert_mod(augmented, row) is not None, key
    checked = 0
    contradiction = None
    added_gauge_pivots = []
    for alpha, beta, epsilon in itertools.product(range(32), repeat=3):
        if gate.form_pair((0,), epsilon)[0] == beta:
            continue
        row = [0] * 126
        for q, label in enumerate(labels):
            source = raw_source(label, alpha, beta, epsilon)
            row[q] = sum(v * source[i] for i, v in functional_nonzero)
        for name, copy in LABELS:
            start = 69 + 2 * LABELS.index((name, copy))
            if name == "form0":
                continue
            for source_copy, index, value in gate.sources(name, epsilon, beta):
                if source_copy == copy:
                    pair = w320_constant(name, index, alpha)
                    row[start] += value * pair[0]
                    row[start + 1] += value * pair[1]
        for q, (name, copy, order, linear) in enumerate(columns):
            if name == "form0":
                continue
            value = sum(source_value * physical_response(
                name, index, alpha, 0, order,
                s32_return1 if linear else s32_return0)
                for source_copy, index, source_value in gate.sources(name, epsilon, beta)
                if source_copy == copy)
            row[87 + q] = value
        row[-1] = -sum(source_value * archived_old_return(
            name, copy, index, alpha)
            for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3")
            for copy, index, source_value in gate.sources(name, epsilon, beta))
        checked += 1
        key = f"gauge:{alpha}:{beta}:{epsilon}"
        source_pivot = insert_mod(basis, row[:-1])
        augmented_pivot = insert_mod(augmented, row)
        if source_pivot is not None:
            assert augmented_pivot is not None
            selected.append((key, row))
            added_gauge_pivots.append([checked, key, source_pivot])
            print("source rank", len(basis), "gauge", checked, key, flush=True)
        elif augmented_pivot is not None:
            exact_basis = {}
            for selected_key, selected_row in selected:
                status, _, _ = exact_insert(exact_basis, selected_row, selected_key)
                assert status != "contradiction"
            status, provenance, residual = exact_insert(exact_basis, row, key)
            assert status == "contradiction", (key, status)
            contradiction = (key, row, provenance, residual)
            break
        if checked % 4000 == 0:
            print("progress", checked, "rank", len(basis), flush=True)
    result = {
        "schema": "direct-p04-w320-s32-corrected-full-gauge-scan-v2",
        "passed": True,
        "gauge_rows_checked": checked,
        "selected_source_rank_mod_prime": len(basis),
        "selected_augmented_rank_mod_prime": len(augmented),
        "added_gauge_pivots": added_gauge_pivots,
        "selected_rows": [[key, row] for key, row in selected],
        "contradiction": None if contradiction is None else {
            "key": contradiction[0], "row": contradiction[1],
            "exact_separator": [[key, str(value)] for key, value in
                                contradiction[2].items() if value],
            "exact_rhs": str(contradiction[3]),
        },
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (REVERSE_SCAN, PREFLIGHT, SOLUTION, LAYOUT, old_source,
                         Path(s32.__file__), Path(gate.__file__), Path(__file__))
        },
        "scope": "Selected corrected W320+S32 reverse basis plus all 31,744 scalar-inactive gauge inputs at one spatial old-A3 output and return charge. Hook1 S32 columns use both symmetric-dual orientations off diagonal. This is a linear outer envelope, not a factorized construction.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, len(basis), len(augmented),
          result["contradiction"] and (result["contradiction"]["key"],
                                       result["contradiction"]["exact_rhs"]))


if __name__ == "__main__":
    main()
