#!/usr/bin/env python3
"""All-charge exact gauge descent of the coupled vector/form/hook W1408 map."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_aux330_variance_canary import spin_action, vector_action
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, hook_return, projector
from p04_new_fermion1408_return_variance_v2 import act_w
from p04_new_fermion1408_three_source_lambda import gauge_sources
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_form11_mixed_source_descent.json"
COEFF = [Fraction(-1, 27), Fraction(20, 27), Fraction(1)]


def gauge_vector_x1(epsilon, beta):
    out = {}
    for a in range(1, 11):
        target, sign = product(C, word(G, (0, a)))[epsilon]
        if target == beta:
            out[a] = sign
    return out


def raw_vector(vector, momentum, spin, bridge=True):
    out = defaultdict(int)
    for a, value in vector.items():
        if a == momentum:
            continue
        pair = tuple(sorted((momentum, a)))
        factor = ETA[a] if bridge else 1
        out[pair[0], pair[1], spin] += (1 if momentum < a else -1) * factor * value
    return {key: value for key, value in out.items() if value}


def vector_covariance(vector, momentum, spin, generator, bridge=True):
    lhs = act_w(raw_vector(vector, momentum, spin, bridge), generator)
    rhs = defaultdict(int)
    acted = defaultdict(int)
    for a, value in vector.items():
        for target, factor in vector_action(*generator, a, True):
            acted[target] += factor * value
    for key, value in raw_vector({k: v for k, v in acted.items() if v},
                                 momentum, spin, bridge).items():
        rhs[key] += value
    for target, factor in vector_action(*generator, momentum, False):
        for key, value in raw_vector(vector, target, spin, bridge).items():
            rhs[key] += factor * value
    target, factor = spin_action(G, *generator, spin)
    for key, value in raw_vector(vector, momentum, target, bridge).items():
        rhs[key] += factor * value
    return lhs == {key: value for key, value in rhs.items() if value}


def mixed_map(hook, form, vector, charge):
    h1 = source_maps(hook, {}, charge)[0]
    f1 = source_maps(form, {}, charge)[0]
    v1 = projector(raw_vector(vector, 0, charge))
    out = {key: COEFF[0] * h1.get(key, 0)
           + COEFF[1] * f1.get(key, 0)
           + v1.get(key, 0)
           for key in set(h1) | set(f1) | set(v1)}
    return {key: value for key, value in out.items() if value}, (h1, f1, v1)


def main():
    covariance = 0
    for generator in itertools.combinations(range(11), 2):
        for vector, momentum, spin in (({1: 1}, 0, 0),
                                        ({0: 1}, 2, 17),
                                        ({7: 1}, 9, 31)):
            assert vector_covariance(vector, momentum, spin, generator, True)
            covariance += 1
    assert not vector_covariance({0: 1}, 2, 17, (0, 1), False)
    checked = 0
    nontrivial_raw = 0
    mutation_detected = False
    for charge in range(32):
        for epsilon in range(32):
            for beta in range(32):
                hook, form = gauge_sources(epsilon, beta)
                vector = gauge_vector_x1(epsilon, beta)
                out, (h1, f1, v1) = mixed_map(hook, form, vector, charge)
                assert not out, (charge, epsilon, beta, next(iter(out.items())))
                nontrivial_raw += bool(h1 or f1 or v1)
                mutation_detected |= bool(v1)
                checked += 1
    assert checked == 32768 and mutation_detected
    nongauge = projected_hook_basis(0, 0, 1)
    w, _ = mixed_map(nongauge, {}, {}, 0)
    assert len(w) == 55
    target = return_full(w)
    assert target[1, 0, 1] == 24
    assert not nongauge.get((1, 0, 1), 0)
    assert all(not H(1, 0, 1, 0, epsilon)
               for epsilon in range(32))
    result = {
        "passed": True,
        "momentum": "e0",
        "map": "P1408[p wedge vector_X1 -(1/27) p.contract hook429 +(20/27) p.contract form165_X0]",
        "source_channels": ["hook429_H1", "form165_X0_F1", "form11_X1_p_wedge_v"],
        "coefficient_vector": [str(x) for x in COEFF],
        "vector_source_all55_three_input_Lie_checks": covariance,
        "vector_missing_metric_boost_mutation_detected": True,
        "new_charges": 32,
        "X_charges": 32,
        "old_gauge_spinors": 32,
        "complete_joint_KA_source_zero_inputs": checked,
        "nontrivial_raw_gauge_inputs": nontrivial_raw,
        "vector_coefficient_mutation_detected": mutation_detected,
        "nongauge_projected_hook_source": "P_hook(T_0;01)",
        "nongauge_W1408_support": len(w),
        "constant_hook_return_H_1_01": str(target[1, 0, 1]),
        "old_frozen_X0Y0_H_1_01": "729/10",
        "coefficient_to_cancel_this_one_AA_cell": "-243/80",
        "scope": "A nonzero strict source-descending coupled map for the displayed K_A and a single A-A cell repair. No complete A-A closure, W gauge graph, old-threeform cross cancellation, or off-shell completion.",
        "input_sha256": {
            "hook_AA_residual": hashlib.sha256((BASE / "new_fermion1408_hook_aa_residual.json").read_bytes()).hexdigest(),
            "nine_channel_kernel": hashlib.sha256((BASE / "new_fermion1408_hook_form165_source_kernel.json").read_bytes()).hexdigest(),
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, nontrivial_raw, len(w), target[1, 0, 1])


if __name__ == "__main__":
    main()
