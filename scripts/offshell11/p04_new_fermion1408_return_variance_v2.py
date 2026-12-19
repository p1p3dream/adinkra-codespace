#!/usr/bin/env python3
"""Exact dual/primal Lorentz canary for the corrected 1408 return tensor."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_return_variance_v2.json"
CG = [product(C, G[i]) for i in range(11)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_return(charge, w, bridge):
    out = defaultdict(int)
    for (a, b, spin), value in w.items():
        for i in range(11):
            beta, sign = CG[i][spin]
            if beta == charge:
                out[i, a, b] += value * sign * (ETA[a] * ETA[b] if bridge else 1)
    return {key: value for key, value in out.items() if value}


def act_w(w, generator):
    out = defaultdict(int)
    for (a, b, spin), value in w.items():
        for target, factor in vector_action(*generator, a, False):
            if target != b:
                key = (min(target, b), max(target, b), spin)
                out[key] += value * factor * (1 if target < b else -1)
        for target, factor in vector_action(*generator, b, False):
            if a != target:
                key = (min(a, target), max(a, target), spin)
                out[key] += value * factor * (1 if a < target else -1)
        target, factor = spin_action(G, *generator, spin)
        out[a, b, target] += value * factor
    return {key: value for key, value in out.items() if value}


def act_dual_target(tensor, generator):
    out = defaultdict(int)
    for (i, a, b), value in tensor.items():
        for target, factor in vector_action(*generator, i, True):
            out[target, a, b] += value * factor
        for target, factor in vector_action(*generator, a, True):
            if target != b:
                key = (i, min(target, b), max(target, b))
                out[key] += value * factor * (1 if target < b else -1)
        for target, factor in vector_action(*generator, b, True):
            if a != target:
                key = (i, min(a, target), max(a, target))
                out[key] += value * factor * (1 if a < target else -1)
    return {key: value for key, value in out.items() if value}


def covariance(charge, w, generator, bridge):
    lhs = act_dual_target(raw_return(charge, w, bridge), generator)
    rhs = defaultdict(int)
    target, factor = spin_action(G, *generator, charge)
    for key, value in raw_return(target, w, bridge).items():
        rhs[key] += factor * value
    for key, value in raw_return(charge, act_w(w, generator), bridge).items():
        rhs[key] += value
    return lhs == {key: value for key, value in rhs.items() if value}


def main():
    assert json.loads((BASE / "new_fermion1408_hook429_probe_v2.json").read_text())["passed"]
    samples = [(0, {(0, 2, 0): 1}),
               (17, {(1, 2, 0): 1}),
               (3, {(2, 4, 17): 1})]
    checked = 0
    for generator in itertools.combinations(range(11), 2):
        for charge, w in samples:
            assert covariance(charge, w, generator, True)
            checked += 1
    assert not covariance(0, {(0, 2, 0): 1}, (0, 1), False)
    result = {
        "passed": True,
        "representation": "W primal Lambda2 V tensor S; target auxiliary dual V* tensor Lambda2 V*; charge input primal S",
        "return_tensor": "T_{i,ab}=eta_a eta_b (C Gamma_i)_{beta,s} W^{ab,s}",
        "all55_three_input_Lie_checks": checked,
        "missing_metric_J01_mutation_detected": True,
        "Young_projection": "Archived hook429 projector is an invariant metric/wedge/trace combination; this canary checks its raw input tensor before projection.",
        "scope": "Typed return-tensor covariance canary, not a complete 1408 quotient map or P04 closure certificate.",
        "input_sha256": {"results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_hook429_probe_v2.json":
                         sha(BASE / "new_fermion1408_hook429_probe_v2.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked)


if __name__ == "__main__":
    main()
