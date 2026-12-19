#!/usr/bin/env python3
"""Check the W1408 pair-return and constant-return source recurrence."""

import hashlib
import json
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
import direct_p04_w1408_full_raw648_separator_v1 as raw
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH, quotient
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DUAL = BASE / "w1408_nonold_return_six_row_v1.json"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SECOND = BASE / "w1408_pair_return_secondjet_screen_v1.json"
OUT = BASE / "w1408_pair_const_secondjet_relation_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    dual, span, second = [json.loads(path.read_text())
                          for path in (DUAL, SPAN, SECOND)]
    assert all(item["passed"] for item in (dual, span, second))
    adjoints = {}
    for mode in (0, 1):
        adjoint = {}
        for a, b in raw.PAIRS:
            for spin in range(32):
                value = 180 * quotient(projector({(a, b, spin): 1}),
                                       dual["six_row_dual"], mode)
                assert value.denominator == 1
                adjoint[a, b, spin] = int(value)
        adjoints[mode] = adjoint

    @lru_cache(maxsize=60000)
    def response_all(name, index, order, mode):
        indices = gate.INDEX[name][index]
        orientations = (indices, indices[::-1]) if name == "hook1" and (
            indices[0] != indices[1]) else (indices,)
        swapped = tuple("y" if label == "x" else
                        "x" if label == "y" else label for label in order)
        total = [0] * 32
        for oriented in orientations:
            for a, b in raw.PAIRS:
                factors = {"x": gate.G[a], "y": gate.G[b], "p": gate.G[0]}
                metric = gate.ETA[a] * gate.ETA[b]
                if name.startswith("form"):
                    factors["A"] = gate.word(gate.G, oriented)
                    for axis in oriented:
                        metric *= gate.ETA[axis]
                else:
                    i, exterior = oriented
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.word(gate.G, exterior)
                    metric *= gate.ETA[i]
                    for axis in exterior:
                        metric *= gate.ETA[axis]
                for sequence, orientation in ((order, 1), (swapped, -1)):
                    action = gate.IDENTITY
                    for label in sequence:
                        action = product(action, factors[label])
                    for charge, (spin, sign) in enumerate(action):
                        total[charge] += orientation * metric * sign * (
                            adjoints[mode][a, b, spin])
        return tuple(total)

    columns = basis_columns(span)
    result = {}
    for name in MATCH:
        constant = [order for n, c, order, mode in columns
                    if n == name and c == 0 and mode == 1]
        linear = [order for n, c, order, mode in columns
                  if n == name and c == 0 and mode == 0]
        assert len(constant) == 1
        checked = 0
        nonzero = 0
        first_nonzero = None
        first_difference = None
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name.startswith("hook") else [(index, 1)])
            direct = [sum(weight * response_all(
                name, j, constant[0], 0)[charge]
                for j, weight in terms) for charge in range(32)]
            paired = [sum(weight * response_all(
                name, j, linear[MATCH[name]], 1)[charge]
                for j, weight in terms) for charge in range(32)]
            for charge, (a, b) in enumerate(zip(direct, paired)):
                checked += 1
                if a:
                    nonzero += 1
                    if first_nonzero is None:
                        first_nonzero = [index, charge, a, b]
                if a + b and first_difference is None:
                    first_difference = [index, charge, a, b]
        assert first_nonzero is not None and first_difference is None
        assert second["physical_secondjet_screen"][name][
            "exact_rank_against_six_row_nonold_dual"] == 1
        result[name] = {
            "physical_generator_charge_rows_checked": checked,
            "nonzero_constant_return_rows": nonzero,
            "first_nonzero_row_scaled_180": first_nonzero,
            "first_recurrence_difference": first_difference,
        }
        print(name, checked, nonzero, first_nonzero, flush=True)
    report = {
        "schema": "direct-p04-w1408-pair-const-secondjet-relation-v1",
        "passed": True,
        "relation": "At p=e0 under the six-output non-old quotient dual, R_pair o S_linear_matched = - R_const o S_constant on every projected physical source generator and charge for each type with a constant W1408 source.",
        "physical_input_replay": result,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DUAL, SPAN, SECOND, Path(__file__))},
        "scope": "Exact fixed-momentum quotient-functional recurrence on the four source types admitting constant W1408 source maps, one copy per type. The Spin(10) orbit completeness certificate promotes these covariant source identities to the full non-old quotient at this momentum. It does not establish a global polynomial identity, factorized repair, gauge descent or off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
