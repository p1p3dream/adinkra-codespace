#!/usr/bin/env python3
"""Independent all-charge gauge and one-cell audit for the coupled W1408 map."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_form_degree01_screen as canonical
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, projector
from p04_new_fermion1408_return_variance_v2 import act_w
from p04_new_fermion1408_three_source_lambda import gauge_sources
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_form11_mixed_source_descent.json"
OUT = BASE / "new_fermion1408_form11_mixed_source_independent_audit.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_x1(epsilon, beta):
    return {canonical.TRIPLES[index][0]: coefficient
            for index, got_beta, coefficient in
            canonical.source_coefficients(C, G, 1, 0, epsilon)
            if got_beta == beta}


def wedge_source(vector, momentum, spin, metric=True):
    out = {}
    for axis, value in vector.items():
        if axis == momentum:
            continue
        a, b = sorted((momentum, axis))
        coefficient = value * (ETA[axis] if metric else 1)
        out[a, b, spin] = out.get((a, b, spin), 0) + (coefficient if momentum < axis else -coefficient)
    return {k: v for k, v in out.items() if v}


def covariance(vector, momentum, spin, generator, metric=True):
    lhs = act_w(wedge_source(vector, momentum, spin, metric), generator)
    rhs = {}
    def add(source):
        for key, value in source.items():
            rhs[key] = rhs.get(key, 0) + value
    acted = {}
    for axis, value in vector.items():
        for target, factor in vector_action(*generator, axis, True):
            acted[target] = acted.get(target, 0) + factor * value
    add(wedge_source(acted, momentum, spin, metric))
    for target, factor in vector_action(*generator, momentum, False):
        add({key: factor * value for key, value in
             wedge_source(vector, target, spin, metric).items()})
    target, factor = spin_action(G, *generator, spin)
    add({key: factor * value for key, value in
         wedge_source(vector, momentum, target, metric).items()})
    return lhs == {k: v for k, v in rhs.items() if v}


def main():
    expected = json.loads(PRODUCER.read_text())
    canonical.TRIPLES = [(axis,) for axis in range(11)]
    canonical.RANK = 1
    assert canonical.X1V == 0
    covariance_checks = 0
    for generator in itertools.combinations(range(11), 2):
        for vector, momentum, spin in (({1: 1}, 0, 0),
                                        ({0: 1}, 2, 17),
                                        ({7: 1}, 9, 31)):
            assert covariance(vector, momentum, spin, generator)
            covariance_checks += 1
    assert covariance_checks == 165
    assert not covariance({0: 1}, 2, 17, (0, 1), False)
    checked = 0
    raw_nonzero = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, form = gauge_sources(epsilon, beta)
            vector = canonical_x1(epsilon, beta)
            for charge in range(32):
                h1 = source_maps(hook, {}, charge)[0]
                f1 = source_maps(form, {}, charge)[0]
                v = projector(wedge_source(vector, 0, charge))
                keys = set(h1) | set(f1) | set(v)
                assert all(27 * v.get(key, 0) - h1.get(key, 0)
                           + 20 * f1.get(key, 0) == 0 for key in keys)
                raw_nonzero += bool(keys)
                checked += 1
    assert checked == 32768 and raw_nonzero == expected["nontrivial_raw_gauge_inputs"]
    h = projected_hook_basis(0, 0, 1)
    h1 = source_maps(h, {}, 0)[0]
    w = {key: -Fraction(value, 27) for key, value in h1.items() if value}
    assert len(w) == 55
    target = return_full(w)
    assert target[1, 0, 1] == 24
    assert not h.get((1, 0, 1))
    report = {
        "schema": "p04-new-fermion1408-form11-mixed-independent-audit-v1",
        "passed": True,
        "canonical_X1_source": "form rank1 xkind1 on old vector0, C Gamma_(0a), no extra eta_0",
        "all_charge_gauge_inputs": checked,
        "nonzero_raw_gauge_inputs": raw_nonzero,
        "all_W_residuals_exact_zero": True,
        "vector_Lie_covariance_checks": covariance_checks,
        "missing_metric_boost_mutation_detected": True,
        "nongauge_W_support": len(w),
        "nongauge_return_H_1_01": str(target[1, 0, 1]),
        "producer_sha256": digest(PRODUCER),
        "scope": "Strict source descent for the three-channel mixed map and one nonzero A-A return cell at p=e0. Full A-A, W gauge graph, other cross blocks, and off-shell closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, digest(OUT))


if __name__ == "__main__":
    main()
