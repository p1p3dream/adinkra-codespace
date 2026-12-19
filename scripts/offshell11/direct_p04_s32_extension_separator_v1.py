#!/usr/bin/env python3
"""Test the W320 separator on a complete first-jet S32 outer envelope."""

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_a3_return_multiplicity_v1 import alternant_multiplicity, tensor
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"
OUT = BASE / "s32_extension_separator_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(name, index, charge, order):
    if name == "form0":
        factors = {"p": gate.G[0]}
        metric = 1
    elif name.startswith("form"):
        axes = gate.INDEX[name][index]
        factors = {"A": gate.word(gate.G, axes), "p": gate.G[0]}
        metric = 1
        for axis in axes:
            metric *= gate.ETA[axis]
    elif name == "hook1":
        a, b = gate.INDEX[name][index]
        factors = {"a": gate.G[a], "b": gate.G[b], "p": gate.G[0]}
        metric = gate.ETA[a] * gate.ETA[b]
    else:
        i, axes = gate.INDEX[name][index]
        factors = {"i": gate.G[i], "A": gate.word(gate.G, axes),
                   "p": gate.G[0]}
        metric = gate.ETA[i]
        for axis in axes:
            metric *= gate.ETA[axis]
    action = gate.IDENTITY
    for factor in order:
        action = product(action, factors[factor])
    spin, sign = action[charge]
    return spin, metric * sign


def response(name, index, charge, return_charge, order, return_map):
    spin, value = source(name, index, charge, order)
    target, sign = return_map[spin]
    return value * sign if target == return_charge else 0


def dual_value(name, copy, order, return_map, dual, preflight):
    result = Fraction(0)
    nonzero = 0
    for key, weight in dual:
        value = 0
        if key.startswith("reverse:"):
            _, row_name, row_copy, index, charge = key.split(":")
            if row_name == name and int(row_copy) == copy:
                value = response(name, int(index), int(charge), 0,
                                 order, return_map)
        else:
            row = preflight["pivot_rows"][int(key.split(":")[1])]
            if row["kind"] == "reverse":
                if name == "form3" and row["copy"] == copy:
                    index = gate.INDEX[name].index(tuple(row["auxiliary_input_triple"]))
                    value = response(name, index, row["source_charge"],
                                     row["return_charge"], order, return_map)
            elif name != "form0":
                value = sum(coefficient * response(
                    name, index, row["source_charge"], 0, order, return_map)
                    for source_copy, index, coefficient in gate.sources(
                        name, row["old_gauge_spinor"], row["old_auxiliary_charge"])
                    if source_copy == copy)
        result += weight * value
        nonzero += bool(value)
    return result, nonzero


def projected_source_cell(name, epsilon, old_charge, source_charge, order, target):
    value = 0
    for _, index, coefficient in gate.sources(name, epsilon, old_charge):
        spin, factor = source(name, index, source_charge, order)
        if spin == target:
            value += coefficient * factor
    return value


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert separator["passed"] and preflight["passed"] and inventory["passed"]
    dual = [(key, Fraction(weight)) for key, weight in separator["exact_separator"]]
    assert len(dual) == 12 and Fraction(separator["exact_separator_on_rhs"]) == -124740
    spinor = Counter({tuple(signs): 1
                      for signs in itertools.product((-1, 1), repeat=5)})
    vector = Counter({(0, 0, 0, 0, 0): 1})
    for axis in range(5):
        for sign in (-2, 2):
            weight = [0] * 5
            weight[axis] = sign
            vector[tuple(weight)] = 1
    square = tensor(spinor, spinor)
    assert alternant_multiplicity(square, 3)[0] == 1
    assert alternant_multiplicity(tensor(vector, square), 3)[0] == 2
    # The p-wedge C Gamma_2 return vanishes on spatial A3 at p=e0.
    constant_return = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    linear_return = product(gate.C, gate.word(gate.G, (0, 3, 4, 5)))
    assert any(linear_return[spin][0] == 0 for spin in range(32))
    dimensions = {"form0": 1, "form1": 2, "form2": 2, "form3": 2,
                  "hook1": 1, "hook2": 1, "hook3": 1}
    type_name = {"form0": "scalar1", "form1": "form11",
                 "form2": "form55", "form3": "form165"}
    for name, count in dimensions.items():
        assert inventory["Hom_rows"][type_name.get(name, name)][
            "momentum_linear_Hom"]["S32"] == count
    form_minors = {}
    for name, first, second in (
        ("form1", (0, 0, 0), (1, 0, 0)),
        ("form2", (0, 0, 17), (10, 0, 14)),
        ("form3", (0, 0, 31), (45, 0, 1)),
    ):
        rows = [[source(name, index, charge, order)[1]
                 if source(name, index, charge, order)[0] == target else 0
                 for order in (("A", "p"), ("p", "A"))]
                for index, charge, target in (first, second)]
        det = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
        assert abs(det) == 2
        form_minors[name] = {"witnesses": [list(first), list(second)],
                             "rows": rows, "determinant": det}
    hook_witnesses = {}
    for name, epsilon, old_charge, source_charge, order, target, expected in (
        ("hook1", 0, 0, 0, ("a", "b", "p"), 17, 11),
        ("hook2", 0, 0, 0, ("A", "p", "i"), 17, 14),
        ("hook3", 0, 1, 0, ("A", "p", "i"), 16, -40),
    ):
        actual = projected_source_cell(name, epsilon, old_charge,
                                       source_charge, order, target)
        assert actual == expected
        hook_witnesses[name] = {"old_gauge_spinor": epsilon,
                                "old_auxiliary_charge": old_charge,
                                "source_charge": source_charge,
                                "order": list(order), "target_spinor": target,
                                "nonzero_projected_cell": actual}
    results = []
    for name in dimensions:
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        orders = (("p",),) if name == "form0" else (
            tuple(itertools.permutations(("A", "p"))) if name.startswith("form")
            else tuple(itertools.permutations(("a", "b", "p"))) if name == "hook1"
            else tuple(itertools.permutations(("A", "i", "p"))))
        for copy in copies:
            for order in orders:
                value, active = dual_value(name, copy, order, constant_return,
                                           dual, preflight)
                assert value == 0, (name, copy, order, value)
                results.append({"source": name, "copy": copy,
                                "degree": "source1_return0", "order": list(order),
                                "active_selected_rows": active, "dual": str(value)})
            if name.startswith("form") and name != "form0":
                assert inventory["Hom_rows"][type_name[name]]["constant_Hom"]["S32"] == 1
                value, active = dual_value(name, copy, ("A",), linear_return,
                                           dual, preflight)
                assert value == 0
                results.append({"source": name, "copy": copy,
                                "degree": "source0_return1", "order": ["A"],
                                "active_selected_rows": active, "dual": str(value)})
    # The scalar constant source is also invisible because the selected gauge
    # rows deliberately avoid the scalar-active seed.
    assert all(row["kind"] != "gauge" or
               gate.form_pair((0,), row["old_gauge_spinor"])[0] != row["old_auxiliary_charge"]
               for row in (preflight["pivot_rows"][int(key.split(":")[1])]
                           for key, _ in dual if key.startswith("seed:")))
    report = {
        "schema": "direct-p04-s32-extension-separator-v1",
        "passed": True,
        "momentum": "e0",
        "spatial_old_A3_target": [3, 4, 5],
        "source_Hom_dimension_across_auxiliary_copies": 16,
        "constant_source_times_spatial_return_dimension": 7,
        "linear_outer_envelope_dimension": 23,
        "form_source_rank_two_minors": form_minors,
        "hook_source_nonzero_projected_witnesses": hook_witnesses,
        "tested_raw_columns": len(results) + 1,
        "scalar_constant_source_selected_rows_zero": True,
        "all_tested_duals_zero": True,
        "separator_rhs": separator["exact_separator_on_rhs"],
        "raw_column_results": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, INVENTORY,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "The saved 12-row W320 separator also annihilates the complete first-jet S32 outer envelope, as bounded by exact Spin(11) Hom dimensions and reached by explicit nonzero form and projected-hook source witnesses. This is separator persistence, not an enlarged-system no-go: new rows might be needed, and modified arrows/gauge remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(results) + 1)


if __name__ == "__main__":
    main()
