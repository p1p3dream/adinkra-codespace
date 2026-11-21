#!/usr/bin/env python3
"""Screen physical W1408 degree-one sources against a non-old A3 dual."""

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
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DUAL = BASE / "w1408_nonold_return_six_row_v1.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
OUT = BASE / "w1408_nonold_source_screen_v1.json"
TRIPLES = list(itertools.combinations(range(1, 11), 3))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quotient_return(w, rows):
    total = Fraction(0)
    for entry in rows:
        triple = TRIPLES[entry["output"] // 32]
        charge = entry["charge"]
        weight = entry["weight"]
        for (a, b, spin), value in w.items():
            if a in triple or b in triple:
                continue
            target, sign = action((a, b) + triple)[spin]
            if target == charge:
                total += weight * value * sign
    return total


def insert_exact(basis, values):
    row = [Fraction(value) for value in values]
    for pivot in sorted(basis):
        if row[pivot]:
            factor = row[pivot]
            row = [a - factor * b for a, b in zip(row, basis[pivot])]
    pivot = next((i for i, value in enumerate(row) if value), None)
    if pivot is None:
        return None
    factor = row[pivot]
    basis[pivot] = [value / factor for value in row]
    return pivot


def main():
    assert not OUT.exists()
    dual = json.loads(DUAL.read_text())
    span = json.loads(SPAN.read_text())
    assert dual["passed"] and span["passed"]
    rows = dual["six_row_dual"]
    adjoint = {}
    for a, b in raw.PAIRS:
        for spin in range(32):
            value = 180 * quotient_return(
                projector({(a, b, spin): 1}), rows)
            assert value.denominator == 1
            adjoint[a, b, spin] = int(value)
    nonzero_adjoint = sum(value != 0 for value in adjoint.values())

    @lru_cache(maxsize=50000)
    def raw_response_all(name, index, order):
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
                elif name == "hook1":
                    i, axis = indices
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.G[axis]
                    metric *= gate.ETA[i] * gate.ETA[axis]
                else:
                    i, exterior = indices
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.word(gate.G, exterior)
                    metric *= gate.ETA[i]
                    for axis in exterior:
                        metric *= gate.ETA[axis]
                for sequence, sign in ((order, 1), (swapped, -1)):
                    action = gate.IDENTITY
                    for label in sequence:
                        action = product(action, factors[label])
                    for charge, (spin, gamma_sign) in enumerate(action):
                        total[charge] += sign * metric * gamma_sign * (
                            adjoint[a, b, spin])
        return tuple(total)

    columns = basis_columns(span)
    result = {}
    for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
        orders = [order for source_name, copy, order, mode in columns
                  if source_name == name and copy == 0 and mode == 0]
        assert len(orders) == raw.COUNTS[name][1]
        basis = {}
        witnesses = []
        checked = 0
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name in ("hook2", "hook3") else [(index, 1)])
            responses = [[sum(weight * raw_response_all(
                name, j, order)[charge] for j, weight in terms)
                for charge in range(32)] for order in orders]
            for charge in range(32):
                values = [response[charge] for response in responses]
                checked += 1
                pivot = insert_exact(basis, values)
                if pivot is not None:
                    witnesses.append({"index": index, "charge": charge,
                                      "pivot": pivot, "row_times_180": values})
                    print(name, "rank", len(basis), "rows", checked,
                          "index", index, "charge", charge, flush=True)
                if len(basis) == len(orders):
                    break
            if len(basis) == len(orders):
                break
            if index and index % 100 == 0:
                print(name, "progress", index, "rank", len(basis),
                      "cache", raw_response_all.cache_info().currsize,
                      flush=True)
        result[name] = {
            "degree_one_source_columns_per_copy": len(orders),
            "physical_generator_charge_rows_checked": checked,
            "exact_rank_against_six_row_quotient_dual": len(basis),
            "selected_witnesses": witnesses,
            "complete_input_sweep": checked == len(gate.INDEX[name]) * 32,
        }
    report = {
        "schema": "direct-p04-w1408-nonold-source-screen-v1",
        "passed": True,
        "quotient_dual": [[entry["output"], entry["weight"]]
                          for entry in rows],
        "projected_ambient_adjoint_nonzero": nonzero_adjoint,
        "source_screen": result,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DUAL, SPAN, Path(raw.__file__),
                                      Path(__file__))},
        "scope": "One six-output quotient functional applied to projected physical auxiliary generators and complete degree-one W1408 source Hom bases, one copy per type. Reaching full rank needs only the stored witnesses; lower ranks require the recorded complete input sweep. Constant-source-times-derivative-return terms and other target quotient components remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), {name: [item["exact_rank_against_six_row_quotient_dual"],
                          item["degree_one_source_columns_per_copy"]]
                     for name, item in result.items()})


if __name__ == "__main__":
    main()
