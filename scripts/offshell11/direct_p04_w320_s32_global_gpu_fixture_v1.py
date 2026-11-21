#!/usr/bin/env python3
"""Stream exact int32 input vectors for a full spatial old-A3 CUDA check."""

import argparse
import hashlib
import itertools
import json
import mmap
import struct
from array import array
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
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SELECTED_TRIPLE = (3, 4, 5)
SELECTED_BOSON = 175
SELECTED_CHARGE = 0


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--reverse-limit", type=int, default=94368)
    parser.add_argument("--gauge-limit", type=int, default=32768)
    args = parser.parse_args()
    assert 0 <= args.reverse_limit <= 94368
    assert 0 <= args.gauge_limit <= 32768
    inputs_path = Path(str(args.prefix) + ".inputs.i32")
    outputs_path = Path(str(args.prefix) + ".outputs.bin")
    receipt_path = Path(str(args.prefix) + ".fixture.json")
    assert not any(path.exists() for path in (inputs_path, outputs_path, receipt_path))
    survivor = json.loads(SURVIVOR.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert survivor["passed"] and solution["passed"]
    coefficients = {int(index): int(Fraction(value)) for index, value in
                    survivor["coefficient_vector"]}
    assert all(index < 69 or index >= 87 for index in coefficients)
    labels = source_labels()
    s32_labels = s32_columns()
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * gate.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    source_types = ("form1", "form2", "form3", "hook1", "hook2", "hook3")
    gate.COEFF = {name: old_coefficients[name] for name in source_types}
    scalar = old_coefficients["form0"][1][0]
    C0 = product(gate.C, gate.G[0])
    scalar_actions = [product(gate.G[0], gate.G[u]) for u in range(11)]
    w320_coefficients = {(name, copy, q): value
                         for index, value in coefficients.items() if index < 69
                         for name, copy, q in (labels[index],)}
    s32_coefficients = [(s32_labels[index - 87], value)
                        for index, value in coefficients.items() if index >= 87]
    assert len(w320_coefficients) + len(s32_coefficients) == 44
    assert all(not linear for (_, _, _, linear), _ in s32_coefficients)

    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    spatial_triples = list(itertools.combinations(range(1, 11), 3))
    all_triples = list(itertools.combinations(range(11), 3))
    bf_indices = array("h")
    bf_values = array("b")
    s32_indices = array("B")
    s32_signs = array("b")
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for triple in spatial_triples:
            boson = 66 + all_triples.index(triple)
            return_map = product(gate.C, gate.word(gate.G, triple))
            inverse_return = [None] * 32
            for source_spin, (return_charge, sign) in enumerate(return_map):
                inverse_return[return_charge] = (source_spin, sign)
            assert all(item is not None for item in inverse_return)
            for return_charge in range(32):
                row = [struct.unpack_from(
                    "<i", raw,
                    offset + 4 * ((return_charge * 231 + boson) * 352 + i))[0]
                    for i in range(352)]
                active = [(i, value) for i, value in enumerate(row) if value]
                assert len(active) == 3
                bf_indices.extend(i for i, _ in active)
                bf_values.extend(value for _, value in active)
                source_spin, sign = inverse_return[return_charge]
                s32_indices.append(source_spin)
                s32_signs.append(sign)
    with outputs_path.open("wb") as stream:
        bf_indices.tofile(stream)
        bf_values.tofile(stream)
        s32_indices.tofile(stream)
        s32_signs.tofile(stream)
    selected_output = spatial_triples.index(SELECTED_TRIPLE) * 32 + SELECTED_CHARGE
    selected_bf = [(bf_indices[3 * selected_output + k],
                    bf_values[3 * selected_output + k]) for k in range(3)]
    selected_s32 = (s32_indices[selected_output], s32_signs[selected_output])

    def add_s32(out, name, copy, index, charge, factor):
        for (source_name, source_copy, order, _), coefficient in s32_coefficients:
            if source_name != name or source_copy != copy:
                continue
            spin, value = s32.source(name, index, charge, order)
            out[spin] += factor * coefficient * value
            if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
                swapped = tuple("b" if label == "a" else
                                "a" if label == "b" else label for label in order)
                spin, value = s32.source(name, index, charge, swapped)
                out[spin] += factor * coefficient * value

    reverse_count = gauge_count = 0
    max_abs_input = 0
    with inputs_path.open("wb") as output:
        for name in ("form0",) + source_types:
            copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
            for copy in copies:
                index_count = 1 if name == "form0" else len(gate.INDEX[name])
                for index in range(index_count):
                    for charge in range(32):
                        if reverse_count >= args.reverse_limit:
                            break
                        vector = [0] * 352
                        spinor = [0] * 32
                        if name == "form0":
                            for u, action in enumerate(scalar_actions):
                                target, sign = action[charge]
                                vector[32 * u + target] += scalar * gate.ETA[u] * sign
                            coefficient = w320_coefficients.get(("form0", 0, 0), 0)
                            if coefficient:
                                source = [0] * 352
                                source[charge] = 1
                                transformed = projected(source)
                                for i, value in enumerate(transformed):
                                    vector[i] += coefficient * value
                        else:
                            orders = (gate.FORM_ORDERS if name.startswith("form") else
                                      gate.H1_ORDERS if name == "hook1" else
                                      gate.HOOK_ORDERS)
                            for q, order in enumerate(orders):
                                old_coefficient = old_coefficients[name][copy][q]
                                new_coefficient = w320_coefficients.get((name, copy, q), 0)
                                if not old_coefficient and not new_coefficient:
                                    continue
                                source = [0] * 352
                                gate.accumulate_y(source, name, index, order, charge, 1)
                                if old_coefficient:
                                    for i, value in enumerate(source):
                                        vector[i] += old_coefficient * value
                                if new_coefficient:
                                    transformed = projected(source)
                                    for i, value in enumerate(transformed):
                                        vector[i] += new_coefficient * value
                            add_s32(spinor, name, copy, index, charge, 1)
                        residual = sum(value * vector[i] for i, value in selected_bf)
                        residual += selected_s32[1] * spinor[selected_s32[0]]
                        assert residual == 0, ("reverse", name, copy, index, charge, residual)
                        values = vector + spinor
                        max_abs_input = max(max_abs_input, *(abs(value) for value in values))
                        assert max_abs_input < 2**31
                        array("i", values).tofile(output)
                        reverse_count += 1
                    if reverse_count >= args.reverse_limit:
                        break
                if reverse_count >= args.reverse_limit:
                    break
            if reverse_count >= args.reverse_limit:
                break
        print("reverse", reverse_count, "max input", max_abs_input, flush=True)
        for alpha, beta, epsilon in itertools.product(range(32), repeat=3):
            if gauge_count >= args.gauge_limit:
                break
            vector = gate.vector(alpha, beta, epsilon)
            scalar_beta, scalar_sign = C0[epsilon]
            if scalar_beta == beta:
                for u, action in enumerate(scalar_actions):
                    target, sign = action[alpha]
                    vector[32 * u + target] += scalar * scalar_sign * gate.ETA[u] * sign
            spinor = [0] * 32
            for (name, copy, q), coefficient in w320_coefficients.items():
                source = raw_source((name, copy, q), alpha, beta, epsilon)
                if not any(source):
                    continue
                transformed = projected(source)
                for i, value in enumerate(transformed):
                    vector[i] += coefficient * value
            for name in source_types:
                for copy, index, source_value in gate.sources(name, epsilon, beta):
                    add_s32(spinor, name, copy, index, alpha, source_value)
            residual = sum(value * vector[i] for i, value in selected_bf)
            residual += selected_s32[1] * spinor[selected_s32[0]]
            assert residual == 0, ("gauge", alpha, beta, epsilon, residual)
            values = vector + spinor
            max_abs_input = max(max_abs_input, *(abs(value) for value in values))
            assert max_abs_input < 2**31
            array("i", values).tofile(output)
            gauge_count += 1
            if gauge_count % 4000 == 0:
                print("gauge", gauge_count, "max input", max_abs_input, flush=True)
    assert inputs_path.stat().st_size == (reverse_count + gauge_count) * 384 * 4
    receipt = {
        "schema": "direct-p04-w320-s32-global-gpu-fixture-v1",
        "passed": True,
        "reverse_inputs": reverse_count,
        "gauge_inputs": gauge_count,
        "input_record_int32": 384,
        "output_rows": 120 * 32,
        "max_abs_input": max_abs_input,
        "selected_output": {"triple": list(SELECTED_TRIPLE),
                            "return_charge": SELECTED_CHARGE,
                            "bf_cells": selected_bf,
                            "s32_cell": selected_s32},
        "input_file": str(inputs_path),
        "input_file_sha256": sha(inputs_path),
        "output_support_file": str(outputs_path),
        "output_support_sha256": sha(outputs_path),
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SURVIVOR, SOLUTION, LAYOUT, old_source,
                         Path(gate.__file__), Path(s32.__file__), Path(__file__))
        },
        "scope": "Exact int32 reverse/gauge residual inputs for a CUDA sweep over all 3840 spatial old-A3 output coordinates. Fixture generation checks the previously solved output row. Input generation uses the all11 old scalar gauge correction and the one-W320 plus one-S32 no-derivative-return candidate.",
    }
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(receipt_path), reverse_count, gauge_count, max_abs_input,
          inputs_path.stat().st_size, flush=True)


if __name__ == "__main__":
    main()
