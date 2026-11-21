#!/usr/bin/env python3
"""Join W1408 source and derivative-return channels under one quotient dual."""

import hashlib
import itertools
import json
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
import direct_p04_w1408_full_raw648_separator_v1 as raw
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_inventory_v1 import action
from direct_p04_w1408_a3_return_covariance_v1 import return_map
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from p04_new_fermion1408_hook429_probe_v2 import ETA, projector, val

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DUAL = BASE / "w1408_nonold_return_six_row_v1.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SCREEN = BASE / "w1408_nonold_source_screen_v1.json"
OUT = BASE / "w1408_nonold_joint_source_screen_v2.json"
TRIPLES = list(itertools.combinations(range(1, 11), 3))
MATCH = {"form2": 0, "form3": 2, "hook2": 2, "hook3": 2}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quotient(w, rows, mode):
    total = Fraction(0)
    for entry in rows:
        triple = TRIPLES[entry["output"] // 32]
        charge = entry["charge"]
        weight = entry["weight"]
        if mode == 0:
            for (a, b, spin), value in w.items():
                if a in triple or b in triple:
                    continue
                target, sign = action((a, b) + triple)[spin]
                if target == charge:
                    total += weight * value * sign
        elif mode == 1:
            for a, b in itertools.combinations(triple, 2):
                remainder = next(axis for axis in triple
                                 if axis not in (a, b))
                parity = (-1) ** (
                    triple.index(a) + triple.index(b) - 1)
                gamma = action((0, remainder))
                for spin in range(32):
                    if gamma[spin][0] == charge:
                        total += weight * val(w, a, b, spin) * parity * (
                            ETA[a] * ETA[b] * gamma[spin][1])
        else:
            assert mode == 2
            for position, axis in enumerate(triple):
                gamma = action(tuple(x for x in triple if x != axis))
                for spin in range(32):
                    if gamma[spin][0] == charge:
                        total += weight * (-1 if position % 2 else 1) * (
                            val(w, 0, axis, spin) * ETA[0] * ETA[axis]
                            * gamma[spin][1])
    return total


def main():
    assert not OUT.exists()
    dual = json.loads(DUAL.read_text())
    span = json.loads(SPAN.read_text())
    screen = json.loads(SCREEN.read_text())
    assert all(item["passed"] for item in (dual, span, screen))
    rows = dual["six_row_dual"]
    adjoints = {}
    for mode in (0, 1, 2):
        values = {}
        for a, b in raw.PAIRS:
            for spin in range(32):
                w = projector({(a, b, spin): 1})
                value = 180 * quotient(w, rows, mode)
                assert value.denominator == 1
                values[a, b, spin] = int(value)
        adjoints[mode] = values
    assert sum(bool(x) for x in adjoints[1].values()) == 6
    assert all(value == 0 for value in adjoints[2].values())
    for ambient in ((1, 2, 17), (1, 2, 0), (0, 1, 31)):
        w = projector({ambient: 1})
        for mode, mode_name in ((1, "pair_gamma"),
                                (2, "momentum_contraction")):
            direct = sum(entry["weight"] * return_map(
                w, entry["charge"], 0, mode_name).get(
                    TRIPLES[entry["output"] // 32], 0)
                for entry in rows)
            assert direct == quotient(w, rows, mode)

    @lru_cache(maxsize=50000)
    def response_all(name, index, order, mode):
        swapped = tuple("y" if label == "x" else
                        "x" if label == "y" else label for label in order)
        orientations = (False, True) if name == "hook1" and (
            gate.INDEX[name][index][0] != gate.INDEX[name][index][1]) else (False,)
        total = [0] * 32
        for orientation in orientations:
            indices = gate.INDEX[name][index]
            if name == "hook1" and orientation:
                indices = indices[::-1]
            for a, b in raw.PAIRS:
                factors = {"x": gate.G[a], "y": gate.G[b], "p": gate.G[0]}
                metric = gate.ETA[a] * gate.ETA[b]
                if name.startswith("form"):
                    factors["A"] = gate.word(gate.G, indices)
                    for axis in indices:
                        metric *= gate.ETA[axis]
                else:
                    i, exterior = indices
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.word(gate.G, exterior)
                    metric *= gate.ETA[i]
                    for axis in exterior:
                        metric *= gate.ETA[axis]
                for sequence, sign in ((order, 1), (swapped, -1)):
                    gamma = gate.IDENTITY
                    for label in sequence:
                        gamma = product(gamma, factors[label])
                    for charge, (spin, gamma_sign) in enumerate(gamma):
                        total[charge] += sign * metric * gamma_sign * (
                            adjoints[mode][a, b, spin])
        return tuple(total)

    columns = basis_columns(span)
    results = {}
    for name, match_index in MATCH.items():
        linear = [order for source, copy, order, mode in columns
                  if source == name and copy == 0 and mode == 0]
        constant = [order for source, copy, order, mode in columns
                    if source == name and copy == 0 and mode == 1]
        assert len(constant) == 1
        count = 0
        basis = {}
        witnesses = []
        first_difference = None
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name.startswith("hook") else [(index, 1)])
            degree_one = [[sum(weight * response_all(
                name, j, order, 0)[charge]
                for j, weight in terms) for charge in range(32)]
                for order in linear]
            derivative = [sum(weight * response_all(
                name, j, constant[0], 1)[charge]
                for j, weight in terms) for charge in range(32)]
            for charge in range(32):
                values = [response[charge] for response in degree_one]
                values.append(derivative[charge])
                if (first_difference is None and
                        degree_one[match_index][charge] != derivative[charge]):
                    first_difference = {
                        "index": index, "charge": charge,
                        "degree_one_times_180": degree_one[match_index][charge],
                        "derivative_times_180": derivative[charge],
                    }
                pivot = insert_exact(basis, values)
                if pivot is not None:
                    witnesses.append({"index": index, "charge": charge,
                                      "pivot": pivot,
                                      "row_times_180": values})
                count += 1
        results[name] = {
            "physical_generator_charge_cells": count,
            "degree_one_source_order": list(linear[match_index]),
            "constant_source_order": list(constant[0]),
            "exact_joint_rank": len(basis),
            "joint_columns": len(linear) + 1,
            "first_quotient_response_difference": first_difference,
            "selected_witnesses": witnesses,
        }
        print(name, count, len(basis), first_difference, flush=True)
    report = {
        "schema": "direct-p04-w1408-nonold-joint-source-screen-v2",
        "passed": True,
        "W1408_projected_ambient_basis": 1760,
        "pair_gamma_quotient_nonzero_basis_responses": 6,
        "momentum_contraction_quotient_nonzero_basis_responses": 0,
        "return_formula_independent_comparisons": 6,
        "physical_joint_source_screen": results,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DUAL, SPAN, SCREEN, Path(__file__))},
        "scope": "Complete projected physical input sweep of degree-one-source/constant-return and constant-source/pair-gamma-derivative-return W1408 columns under one old-BF-annihilating six-output functional at p=e0. The momentum-contraction derivative return has zero response on all 1760 projected ambient basis vectors. Other quotient components and factorized constructions remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
