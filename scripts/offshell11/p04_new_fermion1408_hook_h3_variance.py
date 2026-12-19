#!/usr/bin/env python3
"""All-generator typed covariance of the third hook429-to-twoform-spinor symbol."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import ETA, G
from p04_new_fermion1408_return_variance_v2 import act_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook_h3_variance.json"


def raw_h3(hook, momentum, spin, bridge=True):
    out = defaultdict(int)
    for (i, c, d), value in hook.items():
        if momentum == i:
            continue
        target, sign = product(G[c], G[d])[spin]
        factor = ETA[i] * (ETA[c] * ETA[d] if bridge else 1) * sign * value
        a, b = sorted((momentum, i))
        out[a, b, target] += factor * (1 if momentum < i else -1)
    return {key: value for key, value in out.items() if value}


def raw_h1(hook, momentum, spin, bridge=True):
    out = defaultdict(int)
    for (i, a, b), value in hook.items():
        if i == momentum:
            out[a, b, spin] += value * (ETA[a] * ETA[b] if bridge else 1)
    return {key: value for key, value in out.items() if value}


def raw_h2(hook, momentum, spin, bridge=True):
    out = defaultdict(int)
    for (i, a, b), value in hook.items():
        target, sign = product(G[i], G[momentum])[spin]
        factor = ETA[a] * ETA[b] * ETA[i] if bridge else 1
        out[a, b, target] += value * sign * factor
    return {key: value for key, value in out.items() if value}


def act_hook(hook, generator):
    out = defaultdict(int)
    for (i, c, d), value in hook.items():
        for target, factor in vector_action(*generator, i, True):
            out[target, c, d] += factor * value
        for target, factor in vector_action(*generator, c, True):
            if target != d:
                a, b = sorted((target, d))
                out[i, a, b] += factor * value * (1 if target < d else -1)
        for target, factor in vector_action(*generator, d, True):
            if target != c:
                a, b = sorted((c, target))
                out[i, a, b] += factor * value * (1 if c < target else -1)
    return {key: value for key, value in out.items() if value}


def covariance(raw_map, hook, momentum, spin, generator, bridge):
    lhs = act_w(raw_map(hook, momentum, spin, bridge), generator)
    rhs = defaultdict(int)
    for key, value in raw_map(act_hook(hook, generator), momentum, spin, bridge).items():
        rhs[key] += value
    for target, factor in vector_action(*generator, momentum, False):
        for key, value in raw_map(hook, target, spin, bridge).items():
            rhs[key] += factor * value
    target, factor = spin_action(G, *generator, spin)
    for key, value in raw_map(hook, momentum, target, bridge).items():
        rhs[key] += factor * value
    return lhs == {key: value for key, value in rhs.items() if value}


def main():
    inputs = [({(1, 0, 2): 1}, 0, 0),
              ({(2, 1, 3): 1}, 1, 17),
              ({(10, 0, 4): 1}, 4, 31)]
    checked = 0
    for raw_map in (raw_h1, raw_h2, raw_h3):
        for generator in itertools.combinations(range(11), 2):
            for hook, momentum, spin in inputs:
                assert covariance(raw_map, hook, momentum, spin, generator, True)
                checked += 1
    assert not covariance(raw_h3, {(1, 0, 2): 1}, 0, 0, (0, 1), False)
    result = {
        "passed": True,
        "formulas": ["H1^[ab]=p^i H_i^[ab] epsilon",
                     "H2^[ab]=H_i^[ab] Gamma^i Gamma(p) epsilon",
                     "H3^[ab]=p^[a] H^[b]_{cd} Gamma^c Gamma^d epsilon"],
        "source": "H in V* tensor Lambda2 V*, momentum primal V, spinor primal S",
        "target": "W in Lambda2 V tensor S",
        "all55_three_input_three_map_Lie_checks": checked,
        "missing_dual_gamma_metric_J01_mutation_detected": True,
        "scope": "Raw ambient tensor covariance, followed by invariant P1408 and hook projector. Does not establish gauge descent or a complete 20D source basis.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked)


if __name__ == "__main__":
    main()
