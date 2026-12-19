#!/usr/bin/env python3
"""Exact W1408 hook3 source column breaking the W320 separator."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_mixed_constant_source_basis_v1 import input_action
from direct_p04_w1408_a3_return_inventory_v1 import returns
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import ETA, G, projector
from p04_new_fermion1408_return_variance_v2 import act_w
from p04_new_fermion1408_threeform_curvature import return_covariance, return_form3
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
INVENTORY = BASE / "w1408_a3_return_inventory_v1.json"
OUT = BASE / "w1408_hook3_separator_escape_v1.json"
ORDER = ("i", "p", "A", "x", "y")
SWAPPED = tuple("y" if item == "x" else "x" if item == "y" else item
                for item in ORDER)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(index, charge, momentum=0):
    i, exterior = gate.INDEX["hook3"][index]
    raw = defaultdict(int)
    for a, b in itertools.combinations(range(11), 2):
        factors = {"i": G[i], "p": G[momentum],
                   "A": gate.word(G, exterior), "x": G[a], "y": G[b]}
        metric = ETA[i] * ETA[a] * ETA[b]
        for axis in exterior:
            metric *= ETA[axis]
        for order, orientation in ((ORDER, 1), (SWAPPED, -1)):
            action = gate.IDENTITY
            for label in order:
                action = product(action, factors[label])
            spin, sign = action[charge]
            raw[a, b, spin] += orientation * metric * sign
    return projector({key: value for key, value in raw.items() if value})


def add(out, source_map, scale=1):
    for key, value in source_map.items():
        out[key] += scale * value


def covariance(index, charge, momentum, generator):
    left = act_w(source(index, charge, momentum), generator)
    right = defaultdict(Fraction)
    target, factor = spin_action(G, *generator, charge)
    add(right, source(index, target, momentum), factor)
    for target, factor in input_action("hook3", index, *generator):
        add(right, source(target, charge, momentum), factor)
    for target, factor in vector_action(*generator, momentum, False):
        add(right, source(index, charge, target), factor)
    return left == {key: value for key, value in right.items() if value}


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert separator["passed"] and preflight["passed"] and inventory["passed"]
    assert inventory["constant_return_Hom_dimension"] == 1
    return_equivalence_checks = 0
    for a, b in itertools.combinations(range(11), 2):
        for spin in range(32):
            unit = projector({(a, b, spin): 1})
            assert returns(unit, 0)[0] == -return_form3(unit, 0).get((3, 4, 5), 0)
            return_equivalence_checks += 1
    assert return_equivalence_checks == 1760
    samples = ((0, 0, 0), (1, 14, 0), (100, 17, 0), (500, 0, 0))
    checks = 0
    for generator in itertools.combinations(range(11), 2):
        for index, charge, momentum in samples:
            assert covariance(index, charge, momentum, generator)
            checks += 1
    assert checks == 220
    for generator in itertools.combinations(range(11), 2):
        for charge, w in ((0, source(0, 0)), (17, source(1, 14))):
            assert return_covariance(w, charge, generator, True)
    rows = []
    dual = Fraction(0)
    for key, weight_text in separator["exact_separator"]:
        weight = Fraction(weight_text)
        value = 0
        terms = 0
        if key.startswith("seed:"):
            seed = preflight["pivot_rows"][int(key.split(":")[1])]
            if seed["kind"] == "gauge":
                for copy, index, coefficient in gate.sources(
                        "hook3", seed["old_gauge_spinor"],
                        seed["old_auxiliary_charge"]):
                    assert copy == 0
                    # On the projected W1408 module, the covariant C Gamma5
                    # constant return equals minus the audited cyclic C Gamma1 return.
                    value -= coefficient * return_form3(
                        source(index, seed["source_charge"]), 0).get((3, 4, 5), 0)
                    terms += 1
        rows.append({"key": key, "dual_weight": str(weight),
                     "column_value": str(value), "hook3_input_terms": terms})
        dual += weight * value
    assert dual == Fraction(1296, 11)
    rhs = Fraction(separator["exact_separator_on_rhs"])
    coefficient_to_cancel_this_separator = rhs / dual
    assert coefficient_to_cancel_this_separator == Fraction(-4235, 4)
    report = {
        "schema": "direct-p04-w1408-hook3-separator-escape-v1",
        "passed": True,
        "source": "P1408 of antisymmetrized eta_i eta_A eta_ab Gamma_i Gamma_p Gamma_A Gamma_a Gamma_b on the hook3 auxiliary",
        "return": "unique constant W1408-to-old-A3 channel, normalized as minus the audited cyclic C Gamma1 return",
        "momentum": "e0",
        "spatial_old_A3_target": [3, 4, 5],
        "source_Lorentz_generator_checks": checks,
        "return_Lorentz_generator_checks": 110,
        "constant_return_equivalence_cells": return_equivalence_checks,
        "selected_row_values": rows,
        "dual_on_new_column": str(dual),
        "dual_on_archived_rhs": str(rhs),
        "new_column_coefficient_canceling_only_this_dual": str(coefficient_to_cancel_this_separator),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, INVENTORY,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "One explicit covariant W1408 hook3 source and unique constant return break the saved 12-row W320 plus S32 separator. This only removes that necessary obstruction. It does not solve the selected rows jointly, the remaining gauge/reverse equations, auxiliary closure or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), dual, coefficient_to_cancel_this_separator)


if __name__ == "__main__":
    main()
