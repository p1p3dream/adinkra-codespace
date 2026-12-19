#!/usr/bin/env python3
"""Exact gauge-invariant old-threeform to W1408 curvature channel."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, projector, val
from p04_new_fermion1408_return_variance_v2 import act_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_threeform_curvature.json"


def parity(seq):
    return -1 if sum(seq[i] > seq[j] for i in range(len(seq))
                     for j in range(i + 1, len(seq))) % 2 else 1


def add(out, key, value):
    out[key] += value
    if not out[key]:
        del out[key]


def wedge_p_form3(form, momentum):
    """p_cov wedge A_cov, with p^momentum=1."""
    out = defaultdict(int)
    for triple, value in form.items():
        if momentum in triple:
            continue
        axes = (momentum,) + triple
        add(out, tuple(sorted(axes)), ETA[momentum] * parity(axes) * value)
    return dict(out)


def wedge_p_form2(twoform, momentum):
    out = defaultdict(int)
    for pair, value in twoform.items():
        if momentum in pair:
            continue
        axes = (momentum,) + pair
        add(out, tuple(sorted(axes)), ETA[momentum] * parity(axes) * value)
    return dict(out)


def raw_curvature(form, momentum, spin, bridge=True):
    f4 = wedge_p_form3(form, momentum)
    out = defaultdict(int)
    for axes, value in f4.items():
        for a, b in itertools.combinations(axes, 2):
            i, j = tuple(x for x in axes if x not in (a, b))
            target, sign = product(G[i], G[j])[spin]
            metric = ETA[i] * ETA[j] * ETA[a] * ETA[b] if bridge else 1
            add(out, (a, b, target),
                value * parity((i, j, a, b)) * metric * sign)
    return dict(out)


def act_form3(form, generator):
    out = defaultdict(int)
    for triple, value in form.items():
        for pos, axis in enumerate(triple):
            for target, factor in vector_action(*generator, axis, True):
                axes = list(triple)
                axes[pos] = target
                if len(set(axes)) == 3:
                    add(out, tuple(sorted(axes)), value * factor * parity(axes))
    return dict(out)


def covariance(form, momentum, spin, generator, bridge=True):
    lhs = act_w(raw_curvature(form, momentum, spin, bridge), generator)
    rhs = defaultdict(int)
    for key, value in raw_curvature(act_form3(form, generator),
                                    momentum, spin, bridge).items():
        add(rhs, key, value)
    for target, factor in vector_action(*generator, momentum, False):
        for key, value in raw_curvature(form, target, spin, bridge).items():
            add(rhs, key, factor * value)
    target, factor = spin_action(G, *generator, spin)
    for key, value in raw_curvature(form, momentum, target, bridge).items():
        add(rhs, key, factor * value)
    return lhs == dict(rhs)


CG = [product(C, G[i]) for i in range(11)]


def return_form3(w, charge, bridge=True):
    def raw(i, a, b):
        pair = CG[i]
        metric = ETA[a] * ETA[b] if bridge else 1
        return sum(sign * metric * val(w, a, b, spin)
                   for spin, (beta, sign) in enumerate(pair)
                   if beta == charge)

    out = {}
    for a, b, c in itertools.combinations(range(11), 3):
        value = raw(a, b, c) + raw(b, c, a) + raw(c, a, b)
        if value:
            out[a, b, c] = value
    return out


def return_covariance(w, charge, generator, bridge=True):
    lhs = act_form3(return_form3(w, charge, bridge), generator)
    rhs = defaultdict(Fraction)
    target, factor = spin_action(G, *generator, charge)
    for key, value in return_form3(w, target, bridge).items():
        add(rhs, key, factor * value)
    for key, value in return_form3(act_w(w, generator), charge, bridge).items():
        add(rhs, key, value)
    return lhs == dict(rhs)


def main():
    # d^2=0 is checked on all coordinate gauge twoforms and momentum axes.
    gauge_checks = 0
    for momentum in range(11):
        for pair in itertools.combinations(range(11), 2):
            gauge_form = wedge_p_form2({pair: 1}, momentum)
            assert not wedge_p_form3(gauge_form, momentum)
            for spin in (0, 17, 31):
                assert not raw_curvature(gauge_form, momentum, spin)
                gauge_checks += 1
    assert gauge_checks == 11 * 55 * 3
    samples = [({(1, 2, 3): 1}, 0, 0),
               ({(0, 2, 7): 1}, 1, 17),
               ({(3, 5, 9): 1}, 4, 31)]
    covariance_checks = 0
    for generator in itertools.combinations(range(11), 2):
        for form, momentum, spin in samples:
            assert covariance(form, momentum, spin, generator, True)
            covariance_checks += 1
    assert not covariance({(0, 2, 7): 1}, 1, 17, (0, 3), False)
    form = {(1, 2, 3): 1}
    raw = raw_curvature(form, 0, 0)
    projected = projector(raw)
    assert raw and projected
    return_checks = 0
    w_samples = [{(0, 2, 0): 1}, {(1, 3, 17): 1}, {(4, 9, 31): 1}]
    for generator in itertools.combinations(range(11), 2):
        for charge, w in zip((0, 17, 31), w_samples):
            assert return_covariance(w, charge, generator, True)
            return_checks += 1
    assert not return_covariance({(0, 2, 0): 1}, 0, (0, 1), False)
    returned = return_form3(projected, 0)
    assert returned[1, 2, 3] == Fraction(-7, 5)
    result = {
        "passed": True,
        "source": "old covariant threeform A3",
        "target": "primal gamma-traceless Lambda2V spinor W1408",
        "degree": 1,
        "operator": "P1408[Gamma^i Gamma^j (p_cov wedge A3)_ij{}^ab epsilon]",
        "old_threeform_gauge": "delta A3=p_cov wedge lambda2",
        "all_coordinate_gauge_curvature_zero_checks": gauge_checks,
        "all55_three_input_Lie_checks": covariance_checks,
        "missing_metric_boost_mutation_detected": True,
        "physical_source": "A_123=1 at p=e0 and charge spinor0",
        "raw_W_support": len(raw),
        "projected_W_support": len(projected),
        "constant_return_operator": "cyclic sum (C Gamma_a)_{charge,s} eta_b eta_c W^{bc,s}",
        "return_all55_three_input_Lie_checks": return_checks,
        "return_missing_metric_boost_mutation_detected": True,
        "return_old_threeform_123": str(returned[1, 2, 3]),
        "return_123_nonzero_mod_old_threeform_gauge": True,
        "projected_first_coordinate": {
            "key": list(next(iter(projected))),
            "value": str(next(iter(projected.values()))),
        },
        "scope": "Exact source gauge invariance, typed covariance, nonzero W1408 image and nonzero old-threeform quotient return for one degree-one channel. No cross cancellation, A-to-A closure, or full off-shell completion.",
        "input_sha256": {
            "projector": hashlib.sha256((ROOT / "scripts/offshell11/p04_new_fermion1408_hook429_probe_v2.py").read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(gauge_checks, covariance_checks, len(raw), len(projected))


if __name__ == "__main__":
    main()
