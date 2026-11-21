#!/usr/bin/env python3
"""Solve and exactly replay the corrected W320+S32 selected-row candidate."""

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
import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
import direct_p04_s32_extension_separator_v1 as s32
from direct_p04_w320_s32_corrected_reverse_scan_v2 import s32_columns
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
REVERSE_SCAN = BASE / "w320_s32_corrected_reverse_scan_v2.json"
GAUGE_SCAN = BASE / "w320_s32_corrected_full_gauge_scan_v2.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_s32_no_derivative_return_survivor_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve_selected(rows):
    allowed = [index for index in range(125) if not 69 <= index < 87]
    basis = {}
    independent = []
    for key, row in rows:
        projected = [row[index] for index in allowed]
        if insert_mod(basis, projected) is not None:
            independent.append((key, row))
    assert len(basis) == len(independent) == 45
    pivots = [allowed[index] for index in sorted(basis)]
    matrix = [[Fraction(row[column]) for column in pivots] +
              [Fraction(row[-1])] for _, row in independent]
    for pivot in range(len(independent)):
        target = next(i for i in range(pivot, len(independent)) if matrix[i][pivot])
        matrix[pivot], matrix[target] = matrix[target], matrix[pivot]
        scale = matrix[pivot][pivot]
        matrix[pivot] = [value / scale for value in matrix[pivot]]
        for i in range(len(independent)):
            if i != pivot and matrix[i][pivot]:
                factor = matrix[i][pivot]
                matrix[i] = [a - factor * b for a, b in
                             zip(matrix[i], matrix[pivot])]
    coefficients = {column: matrix[i][-1] for i, column in enumerate(pivots)
                    if matrix[i][-1]}
    assert all(sum(value * row[column] for column, value in coefficients.items())
               == row[-1] for _, row in rows)
    assert all(index < 69 or index >= 87 for index in coefficients)
    return pivots, coefficients


def main():
    assert not OUT.exists()
    reverse_scan = json.loads(REVERSE_SCAN.read_text())
    gauge_scan = json.loads(GAUGE_SCAN.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (reverse_scan, gauge_scan, solution))
    assert reverse_scan["reverse_rows_checked"] == 94368
    assert gauge_scan["gauge_rows_checked"] == 31744
    selected = [(key, row) for key, row in gauge_scan["selected_rows"]]
    pivots, coefficients = solve_selected(selected)
    labels = source_labels()
    columns = s32_columns()
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(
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
        item["irrep"]: [[int(Fraction(value) * gate.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    s32_return0 = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    s32_return1 = product(gate.C, gate.word(gate.G, (0, 3, 4, 5)))

    def physical_response(name, index, charge, return_charge, order, return_map):
        value = s32.response(name, index, charge, return_charge, order, return_map)
        if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
            swapped = tuple("b" if label == "a" else
                            "a" if label == "b" else label for label in order)
            value += s32.response(name, index, charge, return_charge,
                                  swapped, return_map)
        return value

    s32_terms = [(columns[index - 87], value) for index, value in coefficients.items()
                 if index >= 87]
    w320_terms = [(index, value) for index, value in coefficients.items()
                  if index < 87]
    reverse_checked = 0
    first_reverse_residual = None
    for name in ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            for index in range(1 if name == "form0" else len(gate.INDEX[name])):
                for charge in range(32):
                    row = old.reverse_row(name, copy, index, charge, labels,
                                          old_coefficients, bf_nonzero,
                                          functional_nonzero)
                    added = sum(value * row[column] for column, value in w320_terms)
                    for (source_name, source_copy, order, linear), value in s32_terms:
                        if name == source_name and copy == source_copy:
                            added += value * physical_response(
                                name, index, charge, 0, order,
                                s32_return1 if linear else s32_return0)
                    residual = added - row[-1]
                    reverse_checked += 1
                    if residual:
                        first_reverse_residual = [name, copy, index, charge,
                                                  str(residual)]
                        break
                if first_reverse_residual:
                    break
            if first_reverse_residual:
                break
        if first_reverse_residual:
            break
    print("reverse replay", reverse_checked, first_reverse_residual, flush=True)

    @functools.lru_cache(maxsize=None)
    def old_return(name, copy, index, charge):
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
    def constant_pair(name, index, charge):
        return w320_return(constant_source(name, index, charge), (3, 4, 5), 0)

    gauge_checked = 0
    first_gauge_residual = None
    for alpha, beta, epsilon in itertools.product(range(32), repeat=3):
        if gate.form_pair((0,), epsilon)[0] == beta:
            continue
        sources = {name: gate.sources(name, epsilon, beta)
                   for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3")}
        added = Fraction(0)
        for column, value in w320_terms:
            if column < 69:
                source = raw_source(labels[column], alpha, beta, epsilon)
                cell = sum(f * source[i] for i, f in functional_nonzero)
            else:
                name, copy = LABELS[(column - 69) // 2]
                mode = (column - 69) % 2
                cell = sum(source_value * constant_pair(name, index, alpha)[mode]
                           for source_copy, index, source_value in sources[name]
                           if source_copy == copy)
            added += value * cell
        for (name, copy, order, linear), value in s32_terms:
            if name == "form0":
                continue
            return_map = s32_return1 if linear else s32_return0
            cell = sum(source_value * physical_response(
                name, index, alpha, 0, order, return_map)
                for source_copy, index, source_value in sources[name]
                if source_copy == copy)
            added += value * cell
        old_path = sum(source_value * old_return(name, copy, index, alpha)
                       for name, terms in sources.items()
                       for copy, index, source_value in terms)
        residual = added + old_path
        gauge_checked += 1
        if residual:
            first_gauge_residual = [alpha, beta, epsilon, str(residual)]
            break
        if gauge_checked % 4000 == 0:
            print("gauge replay", gauge_checked, flush=True)
    result = {
        "schema": "direct-p04-w320-s32-no-derivative-return-survivor-v1",
        "passed": first_reverse_residual is None and first_gauge_residual is None,
        "selected_exact_rank": len(pivots),
        "nonzero_coefficients": len(coefficients),
        "coefficient_vector": [[column, str(value)] for column, value in
                               sorted(coefficients.items())],
        "reverse_rows_replayed_exactly": reverse_checked,
        "first_reverse_residual": first_reverse_residual,
        "gauge_rows_replayed_exactly": gauge_checked,
        "first_gauge_residual": first_gauge_residual,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (REVERSE_SCAN, GAUGE_SCAN, SOLUTION, LAYOUT, old_source,
                         Path(old.__file__), Path(s32.__file__),
                         Path(gate.__file__), Path(__file__))
        },
        "scope": "Exact selected-row solution with all 18 W320 constant-source-times-derivative-return columns forced zero, replayed on all scanned reverse and scalar-inactive gauge rows at one spatial A3 output and return charge. A surviving vector is a linear outer-envelope candidate, not a complete off-shell construction.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["passed"], reverse_checked, gauge_checked,
          first_reverse_residual, first_gauge_residual)


if __name__ == "__main__":
    main()
