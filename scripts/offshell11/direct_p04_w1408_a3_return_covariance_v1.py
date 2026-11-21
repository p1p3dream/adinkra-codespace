#!/usr/bin/env python3
"""Typed covariance of both spatial W1408 first-jet A3 returns."""

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w1408_a3_return_inventory_v1 import returns as fixed_return
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, projector, val
from p04_new_fermion1408_return_variance_v2 import act_w
from p04_new_fermion1408_threeform_curvature import act_form3

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INVENTORY = BASE / "w1408_a3_return_inventory_v1.json"
OUT = BASE / "w1408_a3_return_covariance_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=None)
def charged_word(axes):
    action = C
    for axis in axes:
        action = product(action, G[axis])
    return action


def return_map(w, charge, momentum, mode, bridge=True):
    out = defaultdict(int)
    for triple in itertools.combinations(range(11), 3):
        if mode == "pair_gamma":
            for (a, b, spin), value in w.items():
                if a not in triple or b not in triple:
                    continue
                remaining = next(axis for axis in triple if axis not in (a, b))
                parity = (-1) ** (triple.index(a) + triple.index(b) - 1)
                target, sign = charged_word((momentum, remaining))[spin]
                if target == charge:
                    metric = ETA[a] * ETA[b] if bridge else 1
                    out[triple] += value * parity * metric * sign
        else:
            assert mode == "momentum_contraction"
            for position, axis in enumerate(triple):
                remaining = tuple(x for x in triple if x != axis)
                action = charged_word(remaining)
                for spin in range(32):
                    value = val(w, momentum, axis, spin)
                    if not value:
                        continue
                    target, sign = action[spin]
                    if target == charge:
                        metric = ETA[momentum] * ETA[axis] if bridge else 1
                        out[triple] += ((-1) ** position) * value * metric * sign
    return {key: value for key, value in out.items() if value}


def covariance(w, charge, momentum, generator, mode, bridge=True):
    left = act_form3(return_map(w, charge, momentum, mode, bridge), generator)
    right = defaultdict(int)
    target, factor = spin_action(G, *generator, charge)
    for key, value in return_map(w, target, momentum, mode, bridge).items():
        right[key] += factor * value
    for key, value in return_map(act_w(w, generator), charge,
                                 momentum, mode, bridge).items():
        right[key] += value
    for target, factor in vector_action(*generator, momentum, False):
        for key, value in return_map(w, charge, target, mode, bridge).items():
            right[key] += factor * value
    return left == {key: value for key, value in right.items() if value}


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"]
    samples = (({(0, 1, 14): 1}, 0, 0),
               ({(1, 2, 17): 1}, 0, 0),
               ({(3, 4, 31): 1}, 7, 2))
    checks = {}
    for mode in ("pair_gamma", "momentum_contraction"):
        count = 0
        for generator in itertools.combinations(range(11), 2):
            for w, charge, momentum in samples:
                assert covariance(w, charge, momentum, generator, mode)
                count += 1
        assert count == 165
        checks[mode] = count
    assert any(not covariance(w, charge, momentum, generator,
                              "pair_gamma", False)
               for generator in itertools.combinations(range(11), 2)
               for w, charge, momentum in samples)
    assert any(not covariance(w, charge, momentum, generator,
                              "momentum_contraction", False)
               for generator in itertools.combinations(range(11), 2)
               for w, charge, momentum in samples)
    for pair, spin in (((1, 2), 17), ((0, 1), 14)):
        w = projector({(pair[0], pair[1], spin): 1})
        fixed = fixed_return(w, 0)
        assert fixed[1] == return_map(w, 0, 0, "pair_gamma").get((3, 4, 5), 0)
        assert fixed[2] == return_map(w, 0, 0,
                                      "momentum_contraction").get((3, 4, 5), 0)
    report = {
        "schema": "direct-p04-w1408-a3-return-covariance-v1",
        "passed": True,
        "all55_three_input_checks_per_return": checks,
        "missing_metric_mutations_detected": True,
        "fixed_spatial_witnesses_replayed": 2,
        "spatial_return_minor": inventory["spatial_return_two_by_two_determinant"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(__file__),
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_hook429_probe_v2.py",
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_threeform_curvature.py",
                                      ROOT / "scripts/offshell11/p04_new_fermion1408_return_variance_v2.py")},
        "scope": "Both explicit spatial first-jet W1408-to-A3 returns are Lorentz-equivariant. Together with their nonzero 2x2 projected minor, the character count three and the one-dimensional pure p-wedge kernel, they span the spatially active quotient. This does not impose gauge descent or solve the joint P04 equations.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks)


if __name__ == "__main__":
    main()
