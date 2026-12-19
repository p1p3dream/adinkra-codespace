#!/usr/bin/env python3
"""Exact W1408 to old-A3 return count and spatial first-jet witnesses."""

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_a3_return_multiplicity_v1 import alternant_multiplicity, tensor
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"
OUT = BASE / "w1408_a3_return_inventory_v1.json"
TARGET = (3, 4, 5)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def action(axes):
    result = C
    for axis in axes:
        result = product(result, G[axis])
    return result


def returns(w, charge=0):
    constant = first = second = 0
    for (a, b, spin), value in w.items():
        if a not in TARGET and b not in TARGET:
            target, sign = action((a, b) + TARGET)[spin]
            if target == charge:
                constant += value * sign
        if a in TARGET and b in TARGET:
            remaining = tuple(axis for axis in TARGET if axis not in (a, b))
            parity = (-1) ** (TARGET.index(a) + TARGET.index(b) - 1)
            target, sign = action((0,) + remaining)[spin]
            if target == charge:
                first += value * parity * ETA[a] * ETA[b] * sign
        if a == 0 and b in TARGET:
            remaining = tuple(axis for axis in TARGET if axis != b)
            parity = (-1) ** TARGET.index(b)
            target, sign = action(remaining)[spin]
            if target == charge:
                second += value * parity * ETA[0] * ETA[b] * sign
    return constant, first, second


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"]
    source_counts = {name: [item["constant_Hom"]["gamma_traceless_twoform_spinor1408"],
                            item["momentum_linear_Hom"]["gamma_traceless_twoform_spinor1408"]]
                     for name, item in inventory["Hom_rows"].items()}
    assert source_counts == {
        "scalar1": [0, 0], "form11": [0, 1], "form55": [1, 2],
        "form165": [1, 3], "hook1": [0, 1], "hook2": [1, 3],
        "hook3": [1, 4]}
    spinor = Counter({tuple(signs): 1
                      for signs in itertools.product((-1, 1), repeat=5)})
    vector = Counter({(0, 0, 0, 0, 0): 1})
    for axis in range(5):
        for sign in (-2, 2):
            weight = [0] * 5
            weight[axis] = sign
            vector[tuple(weight)] = 1
    exterior2 = Counter()
    weights = list(vector.elements())
    for i, j in itertools.combinations(range(11), 2):
        exterior2[tuple(weights[i][axis] + weights[j][axis]
                        for axis in range(5))] += 1
    square = tensor(spinor, spinor)
    ambient = tensor(exterior2, square)
    gamma_trace = tensor(vector, square)
    projected = {key: ambient.get(key, 0) - gamma_trace.get(key, 0)
                 for key in set(ambient) | set(gamma_trace)}
    assert sum(projected.values()) == 1408 * 32
    constant = alternant_multiplicity(projected, 3)[0]
    linear = alternant_multiplicity(tensor(vector, projected), 3)[0]
    twoform = alternant_multiplicity(projected, 2)[0]
    assert (constant, linear, twoform) == (1, 3, 1)
    samples = {}
    for pair, spin in (((0, 1), 31), ((1, 2), 17), ((0, 1), 14)):
        image = projector({(pair[0], pair[1], spin): 1})
        samples[f"{pair[0]},{pair[1]},{spin}"] = [str(value) for value in returns(image)]
    assert samples == {
        "0,1,31": ["-1/15", "0", "0"],
        "1,2,17": ["0", "1/15", "1/15"],
        "0,1,14": ["0", "1/15", "-4/15"],
    }
    determinant = Fraction(1, 15) * Fraction(-4, 15) - Fraction(1, 15) * Fraction(1, 15)
    assert determinant == Fraction(-1, 45)
    report = {
        "schema": "direct-p04-w1408-a3-return-inventory-v1",
        "passed": True,
        "constant_return_Hom_dimension": constant,
        "momentum_linear_return_Hom_dimension": linear,
        "pure_p_wedge_channel_dimension": twoform,
        "spatially_active_linear_return_dimension": linear - twoform,
        "degree_one_source_Hom_across_auxiliary_copies": 20,
        "constant_source_Hom_across_auxiliary_copies": 6,
        "mixed_linear_outer_envelope_dimension": 20 + 6 * (linear - twoform),
        "source_counts_by_irrep_constant_then_linear": source_counts,
        "projected_return_witnesses": samples,
        "spatial_return_two_by_two_determinant": str(determinant),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(__file__),
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_hook429_probe_v2.py")},
        "scope": "Exact Spin(11) return/source counts and pointwise nonzero projected W1408 return witnesses at p=e0. The two spatial first-jet tensors attain the character bound after the pure p-wedge channel is removed. No full source basis, gauge/reverse join, covariance replay or off-shell closure is claimed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["mixed_linear_outer_envelope_dimension"])


if __name__ == "__main__":
    main()
