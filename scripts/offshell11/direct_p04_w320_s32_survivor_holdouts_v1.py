#!/usr/bin/env python3
"""Test the no-derivative-return survivor on independent A3/charge holdouts."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_s32_corrected_reverse_scan_v2 import s32_columns
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import direct_p04_s32_extension_separator_v1 as s32
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SURVIVOR = BASE / "w320_s32_no_derivative_return_survivor_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_s32_no_derivative_return_holdouts_v1.json"
TRIPLES = ((1, 2, 3), (1, 2, 4), (3, 4, 5), (6, 7, 8))
CHARGES = (0, 1, 21, 30)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    survivor = json.loads(SURVIVOR.read_text())
    solution = json.loads(SOLUTION.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    assert all(item["passed"] for item in (survivor, solution, preflight))
    coefficients = {int(i): Fraction(value) for i, value in
                    survivor["coefficient_vector"]}
    assert all(i < 69 or i >= 87 for i in coefficients)
    labels = source_labels()
    s32_labels = s32_columns()
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * gate.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    gauge_inputs = {
        (row["source_charge"], row["old_auxiliary_charge"], row["old_gauge_spinor"])
        for row in preflight["pivot_rows"] if row["kind"] == "gauge"
    }
    gauge_inputs.update(
        (alpha, beta, epsilon)
        for alpha, beta, epsilon in itertools.product(
            (0, 1, 17, 31), (0, 1, 2, 18), (0, 14, 17, 31))
        if gate.form_pair((0,), epsilon)[0] != beta
    )
    source_types = ("form1", "form2", "form3", "hook1", "hook2", "hook3")
    reverse_inputs = []
    for name in source_types:
        copies = (0, 1) if name.startswith("form") else (0,)
        indices = sorted({0, 1, 10, min(53, len(gate.INDEX[name]) - 1)})
        reverse_inputs.extend((name, copy, index, charge)
                              for copy in copies for index in indices
                              for charge in (0, 1, 14, 17, 24, 31))
    return_checks = []
    first_residual = None
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for triple in TRIPLES:
            boson = 66 + list(itertools.combinations(range(11), 3)).index(triple)
            return_map = product(gate.C, gate.word(gate.G, triple))
            for return_charge in CHARGES:
                bf = [struct.unpack_from(
                    "<i", raw,
                    offset + 4 * ((return_charge * 231 + boson) * 352 + i))[0]
                    for i in range(352)]
                active_bf = [(i, value) for i, value in enumerate(bf) if value]
                assert len(active_bf) == 3

                def paired_y(name, index, order, source_charge):
                    vector = [0] * 352
                    gate.accumulate_y(vector, name, index, order, source_charge, 1)
                    old_value = sum(value * vector[i] for i, value in active_bf)
                    transformed = projected(vector)
                    new_value = sum(value * transformed[i]
                                    for i, value in active_bf)
                    return old_value, new_value

                def s32_value(name, index, source_charge, order):
                    value = s32.response(name, index, source_charge,
                                         return_charge, order, return_map)
                    if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
                        swapped = tuple("b" if label == "a" else
                                        "a" if label == "b" else label for label in order)
                        value += s32.response(name, index, source_charge,
                                              return_charge, swapped, return_map)
                    return value

                reverse_checked = 0
                for name, copy, index, source_charge in reverse_inputs:
                    orders = (gate.FORM_ORDERS if name.startswith("form") else
                              gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
                    residual = Fraction(0)
                    for q, order in enumerate(orders):
                        old_value, new_value = paired_y(
                            name, index, order, source_charge)
                        residual += old_coefficients[name][copy][q] * old_value
                        residual += coefficients.get(
                            labels.index((name, copy, q)), 0) * new_value
                    for column, value in coefficients.items():
                        if column < 87:
                            continue
                        source_name, source_copy, order, linear = s32_labels[column - 87]
                        if source_name == name and source_copy == copy and not linear:
                            residual += value * s32_value(
                                name, index, source_charge, order)
                    reverse_checked += 1
                    if residual and first_residual is None:
                        first_residual = [list(triple), return_charge, "reverse",
                                          name, copy, index, source_charge,
                                          str(residual)]
                gauge_checked = 0
                for alpha, beta, epsilon in sorted(gauge_inputs):
                    sources = {name: gate.sources(name, epsilon, beta)
                               for name in source_types}
                    residual = Fraction(0)
                    for name in source_types:
                        orders = (gate.FORM_ORDERS if name.startswith("form") else
                                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
                        for copy, index, source_value in sources[name]:
                            for q, order in enumerate(orders):
                                old_value, _ = paired_y(name, index, order, alpha)
                                residual += source_value * old_coefficients[name][copy][q] * old_value
                    for column, value in coefficients.items():
                        if column >= 69:
                            continue
                        vector = raw_source(labels[column], alpha, beta, epsilon)
                        transformed = projected(vector)
                        residual += value * sum(v * transformed[i]
                                                for i, v in active_bf)
                    for column, value in coefficients.items():
                        if column < 87:
                            continue
                        name, copy, order, linear = s32_labels[column - 87]
                        if linear or name == "form0":
                            continue
                        residual += value * sum(source_value * s32_value(
                            name, index, alpha, order)
                            for source_copy, index, source_value in sources[name]
                            if source_copy == copy)
                    gauge_checked += 1
                    if residual and first_residual is None:
                        first_residual = [list(triple), return_charge, "gauge",
                                          alpha, beta, epsilon, str(residual)]
                return_checks.append({"triple": list(triple),
                                      "return_charge": return_charge,
                                      "reverse_rows": reverse_checked,
                                      "gauge_rows": gauge_checked})
                print(triple, return_charge, reverse_checked, gauge_checked,
                      first_residual, flush=True)
    report = {
        "schema": "direct-p04-w320-s32-no-derivative-return-holdouts-v1",
        "passed": first_residual is None,
        "outputs_checked": return_checks,
        "first_residual": first_residual,
        "reverse_input_count_per_output": len(reverse_inputs),
        "gauge_input_count_per_output": len(gauge_inputs),
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SURVIVOR, SOLUTION, PREFLIGHT, LAYOUT, old_source,
                         Path(s32.__file__), Path(gate.__file__), Path(__file__))
        },
        "scope": "Exact sampled return-charge and spatial-A3-target holdouts for the no-derivative-return survivor. This is not exhaustive in output or input and does not establish closure or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["passed"], first_residual)


if __name__ == "__main__":
    main()
