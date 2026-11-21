#!/usr/bin/env python3
"""Audited W1408 form3-copy1 channel against the new eight-row separator."""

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
from p04_new_fermion1408_threeform_curvature import raw_curvature, return_form3
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
EIGHT = BASE / "w1408_hook3_eight_row_obstruction_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
CURVATURE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_threeform_curvature.json"
OUT = BASE / "w1408_form3copy1_eight_dual_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=None)
def adjoint(a, b, spin, charge):
    return returns(projector({(a, b, spin): 1}), charge)[0]


def raw_clifford(index, source_charge, return_charge):
    exterior = gate.INDEX["form3"][index]
    metric_exterior = 1
    for axis in exterior:
        metric_exterior *= ETA[axis]
    total = Fraction(0)
    for a, b in itertools.combinations(range(11), 2):
        factors = {"A": gate.word(G, exterior), "p": G[0],
                   "x": G[a], "y": G[b]}
        for order, orientation in (
                (("A", "p", "x", "y"), 1),
                (("A", "p", "y", "x"), -1)):
            action = gate.IDENTITY
            for label in order:
                action = product(action, factors[label])
            spin, sign = action[source_charge]
            total += orientation * metric_exterior * ETA[a] * ETA[b] * (
                sign * adjoint(a, b, spin, return_charge))
    return total


def main():
    assert not OUT.exists()
    eight = json.loads(EIGHT.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    curvature = json.loads(CURVATURE.read_text())
    assert eight["passed"] and preflight["passed"] and curvature["passed"]
    sparse = defaultdict(Fraction)
    for key, weight_text in eight["separator"]:
        weight = Fraction(weight_text)
        if not key.startswith("seed:"):
            continue
        seed = preflight["pivot_rows"][int(key.split(":")[1])]
        if seed["kind"] == "reverse":
            if seed["copy"] == 1:
                index = gate.INDEX["form3"].index(tuple(seed["auxiliary_input_triple"]))
                sparse[index, seed["source_charge"], seed["return_charge"]] += weight
        else:
            for copy, index, coefficient in gate.sources(
                    "form3", seed["old_gauge_spinor"],
                    seed["old_auxiliary_charge"]):
                if copy == 1:
                    sparse[index, seed["source_charge"], 0] += weight * coefficient
    sparse = {key: value for key, value in sparse.items() if value}
    assert len(sparse) == 6
    terms = []
    dual = Fraction(0)
    independent = Fraction(0)
    for (index, source_charge, return_charge), weight in sorted(sparse.items()):
        exterior = gate.INDEX["form3"][index]
        image = projector(raw_curvature({exterior: 1}, 0, source_charge))
        value = -return_form3(image, return_charge).get((3, 4, 5), 0)
        raw_value = raw_clifford(index, source_charge, return_charge)
        assert raw_value == 8 * value
        dual += weight * value
        independent += weight * raw_value
        terms.append({"form3_index": index, "triple": list(exterior),
                      "source_charge": source_charge,
                      "return_charge": return_charge,
                      "input_weight": str(weight),
                      "curvature_return": str(value),
                      "raw_Clifford_return": str(raw_value)})
    assert dual == -3 and independent == -24
    report = {
        "schema": "direct-p04-w1408-form3copy1-eight-dual-v1",
        "passed": True,
        "source": "audited p wedge form3 curvature into projected W1408, applied to auxiliary form3 copy1",
        "return": "unique constant W1408-to-old-A3 return",
        "effective_input_tuples": terms,
        "dual_on_curvature_column": str(dual),
        "dual_on_independent_raw_Clifford_column": str(independent),
        "exact_raw_to_curvature_factor": 8,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (EIGHT, PREFLIGHT, CURVATURE,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "One audited W1408 form3-copy1 source-return channel escapes the new eight-row hook3 obstruction. Independent raw Clifford evaluation agrees on all six effective input tuples. No joint fit, full 32-channel W1408 search, auxiliary closure or irreducibility is claimed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), dual, independent)


if __name__ == "__main__":
    main()
