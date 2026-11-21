#!/usr/bin/env python3
"""Screen first-jet W1408 sources against pair-gamma second-jet returns."""

import hashlib
import itertools
import json
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
import direct_p04_w1408_full_raw648_separator_v1 as raw
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH, quotient
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w1408_source_old_overlap_kernel_v1 import KERNEL
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DUAL = BASE / "w1408_nonold_return_six_row_v1.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
OUT = BASE / "w1408_pair_return_secondjet_screen_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    dual = json.loads(DUAL.read_text())
    span = json.loads(SPAN.read_text())
    assert dual["passed"] and span["passed"]
    adjoint = {}
    for a, b in raw.PAIRS:
        for spin in range(32):
            value = 180 * quotient(projector({(a, b, spin): 1}),
                                   dual["six_row_dual"], 1)
            assert value.denominator == 1
            adjoint[a, b, spin] = int(value)
    assert sum(bool(value) for value in adjoint.values()) == 6

    @lru_cache(maxsize=50000)
    def response_all(name, index, order):
        swapped = tuple("y" if label == "x" else
                        "x" if label == "y" else label for label in order)
        indices = gate.INDEX[name][index]
        orientations = (indices, indices[::-1]) if name == "hook1" and (
            indices[0] != indices[1]) else (indices,)
        total = [0] * 32
        for oriented in orientations:
            for a, b in raw.PAIRS:
                factors = {"x": gate.G[a], "y": gate.G[b], "p": gate.G[0]}
                metric = gate.ETA[a] * gate.ETA[b]
                if name.startswith("form"):
                    factors["A"] = gate.word(gate.G, oriented)
                    for axis in oriented:
                        metric *= gate.ETA[axis]
                elif name == "hook1":
                    i, axis = oriented
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.G[axis]
                    metric *= gate.ETA[i] * gate.ETA[axis]
                else:
                    i, exterior = oriented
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
                            adjoint[a, b, spin])
        return tuple(total)

    columns = basis_columns(span)
    result = {}
    for name in KERNEL:
        orders = [order for source_name, copy, order, mode in columns
                  if source_name == name and copy == 0 and mode == 0]
        assert len(orders) == len(KERNEL[name])
        basis = {}
        witnesses = []
        checked = 0
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name in ("hook2", "hook3") else [(index, 1)])
            responses = [[sum(weight * response_all(
                name, j, order)[charge] for j, weight in terms)
                for charge in range(32)] for order in orders]
            for charge in range(32):
                kernel_value = sum(coefficient * response[charge]
                                   for coefficient, response in
                                   zip(KERNEL[name], responses))
                values = [kernel_value]
                if name in MATCH:
                    values.append(responses[MATCH[name]][charge])
                pivot = insert_exact(basis, values)
                checked += 1
                if pivot is not None:
                    witnesses.append({"input_index": index,
                                      "source_charge": charge,
                                      "pivot": pivot,
                                      "row_times_180": values})
                    print(name, "rank", len(basis), "input", index,
                          "charge", charge, flush=True)
                if len(basis) == len(values):
                    break
            if len(basis) == len(values):
                break
        result[name] = {
            "tested_physical_generator_charge_rows": checked,
            "columns": ["old_overlap_kernel"] +
                (["matched_constant_source_linear_order"]
                 if name in MATCH else []),
            "exact_rank_against_six_row_nonold_dual": len(basis),
            "selected_witnesses": witnesses,
            "complete_input_sweep": checked == 32 * len(gate.INDEX[name]),
        }
        print(name, result[name]["exact_rank_against_six_row_nonold_dual"],
              checked, flush=True)
    report = {
        "schema": "direct-p04-w1408-pair-return-secondjet-screen-v1",
        "passed": True,
        "physical_secondjet_screen": result,
        "projected_ambient_pair_adjoint_support": 6,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DUAL, SPAN, Path(__file__))},
        "scope": "Exact six-output non-old functional on pair-gamma derivative returns of the first-jet old-overlap kernel and matched first-jet source maps. Full-rank findings use compact physical-input minors; lower ranks are swept on all recorded projected physical generators. This is a necessary second-jet screen for factorized one-copy W1408 maps with source and return degree at most one. It does not allow degree-two source counterterms, multiple W1408 copies or other target arrows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
