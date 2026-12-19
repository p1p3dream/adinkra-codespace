#!/usr/bin/env python3
"""Full raw Clifford W1408 first-jet response on the two-channel separator."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w1408_a3_return_inventory_v1 import returns
from p04_new_fermion1408_hook429_probe_v2 import ETA, G, projector
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w1408_two_channel_eight_row_obstruction_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOURCE_SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
RETURN_BASIS = BASE / "w1408_a3_return_covariance_v1.json"
OUT = BASE / "w1408_full_raw648_separator_v1.json"
PAIRS = list(itertools.combinations(range(11), 2))
COUNTS = {"form1": (0, 1), "form2": (1, 2), "form3": (1, 3),
          "hook1": (0, 1), "hook2": (1, 3), "hook3": (1, 4)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=None)
def adjoint(a, b, spin, return_charge):
    return returns(projector({(a, b, spin): 1}), return_charge)


@lru_cache(maxsize=None)
def raw_cell(name, index, source_charge, order, a, b, swap_input=False):
    indices = gate.INDEX[name][index]
    if name == "hook1" and swap_input:
        indices = indices[::-1]
    factors = {"x": G[a], "y": G[b], "p": G[0]}
    metric = ETA[a] * ETA[b]
    if name.startswith("form"):
        factors["A"] = gate.word(G, indices)
        for axis in indices:
            metric *= ETA[axis]
    elif name == "hook1":
        i, axis = indices
        factors["i"] = G[i]
        factors["A"] = G[axis]
        metric *= ETA[i] * ETA[axis]
    else:
        i, exterior = indices
        factors["i"] = G[i]
        factors["A"] = gate.word(G, exterior)
        metric *= ETA[i]
        for axis in exterior:
            metric *= ETA[axis]
    action = gate.IDENTITY
    for label in order:
        action = product(action, factors[label])
    spin, sign = action[source_charge]
    return spin, metric * sign


def sparse_input(name, copy, weights, preflight):
    coefficients = defaultdict(Fraction)
    for key, weight in weights:
        if key.startswith("reverse:") or key.startswith("holdout:"):
            _, row_name, row_copy, index, charge = key.split(":")
            if row_name == name and int(row_copy) == copy:
                coefficients[int(index), int(charge), 0] += weight
            continue
        seed = preflight["pivot_rows"][int(key.split(":")[1])]
        if seed["kind"] == "reverse":
            if name == "form3" and seed["copy"] == copy:
                index = gate.INDEX[name].index(tuple(seed["auxiliary_input_triple"]))
                coefficients[index, seed["source_charge"],
                             seed["return_charge"]] += weight
        else:
            for source_copy, index, value in gate.sources(
                    name, seed["old_gauge_spinor"],
                    seed["old_auxiliary_charge"]):
                if source_copy == copy:
                    coefficients[index, seed["source_charge"], 0] += weight * value
    return [(index, source_charge, return_charge, value)
            for (index, source_charge, return_charge), value in coefficients.items()
            if value]


def dual_response(name, terms, order, mode):
    swapped = tuple("y" if label == "x" else "x" if label == "y" else label
                    for label in order)
    total = Fraction(0)
    for index, source_charge, return_charge, weight in terms:
        orientations = (False, True) if name == "hook1" and (
            gate.INDEX[name][index][0] != gate.INDEX[name][index][1]) else (False,)
        for swap_input in orientations:
            for a, b in PAIRS:
                spin, coefficient = raw_cell(name, index, source_charge,
                                             order, a, b, swap_input)
                total += weight * coefficient * adjoint(
                    a, b, spin, return_charge)[mode]
                spin, coefficient = raw_cell(name, index, source_charge,
                                             swapped, a, b, swap_input)
                total -= weight * coefficient * adjoint(
                    a, b, spin, return_charge)[mode]
    return total


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    source_span = json.loads(SOURCE_SPAN.read_text())
    return_basis = json.loads(RETURN_BASIS.read_text())
    assert all(item["passed"] for item in (
        separator, preflight, source_span, return_basis))
    assert source_span["degree_one_Hom_across_auxiliary_copies"] == 20
    assert source_span["constant_Hom_across_auxiliary_copies"] == 6
    assert return_basis["spatial_return_minor"] == "-1/45"
    weights = [(key, Fraction(value)) for key, value in separator["separator"]]
    counts = {}
    total_raw = 0
    for name, (constant, linear) in COUNTS.items():
        copies = (0, 1) if name.startswith("form") else (0,)
        for copy in copies:
            terms = sparse_input(name, copy, weights, preflight)
            factors = (("A", "x", "y") if name.startswith("form")
                       else ("i", "A", "x", "y"))
            checked = 0
            for order in itertools.permutations(factors + ("p",)):
                value = dual_response(name, terms, order, 0)
                assert value == 0, (name, copy, order, value)
                checked += 1
            if constant:
                for order in itertools.permutations(factors):
                    for mode in (1, 2):
                        value = dual_response(name, terms, order, mode)
                        assert value == 0, (name, copy, order, mode, value)
                        checked += 1
            counts[f"{name}:copy{copy}"] = {
                "effective_input_tuples": len(terms),
                "raw_columns_annihilated": checked,
                "source_Hom_constant_then_linear": [constant, linear],
            }
            total_raw += checked
    assert total_raw == 648
    assert 20 + 6 * 2 == 32
    report = {
        "schema": "direct-p04-w1408-full-raw648-separator-v1",
        "passed": True,
        "raw_W1408_columns_annihilated": total_raw,
        "equivariant_W1408_first_jet_outer_dimension": 32,
        "source_degree_one_Hom": 20,
        "constant_source_Hom_times_two_spatial_returns": 12,
        "per_type_copy_counts": counts,
        "separator_rhs": separator["exact_rhs_combination"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, SOURCE_SPAN,
                                      RETURN_BASIS, Path(gate.__file__),
                                      Path(__file__))},
        "scope": "The exact eight-row separator annihilates all 648 antisymmetrized raw Clifford source-return columns, which span the 32-dimensional W1408 first-jet equivariant outer envelope by the independent Hom and return-basis receipts. Together with the saved zero on all W320 columns, this excludes the specified W320 plus W1408 fixed-arrow/gauge first-jet repair. S32 admixtures, changed arrows/gauge, higher degree, nonlocality, other parents and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), total_raw, report["equivariant_W1408_first_jet_outer_dimension"])


if __name__ == "__main__":
    main()
