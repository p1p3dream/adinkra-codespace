#!/usr/bin/env python3
"""Exact Spin10 560+560 witness in the source-descending W1408 channel."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import G, hook_return
from p04_new_fermion1408_return_variance_v2 import act_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_spin10_560_probe.json"
AXES = range(1, 11)


def add(out, key, value):
    out[key] += value
    if not out[key]:
        del out[key]


def spatial_tau(w):
    out = defaultdict(Fraction)
    for (a, b, spin), value in w.items():
        assert a > 0 and b > 0
        target, sign = G[a][spin]
        add(out, (b, target), value * sign)
        target, sign = G[b][spin]
        add(out, (a, target), -value * sign)
    return dict(out)


def spatial_i(phi):
    out = defaultdict(Fraction)
    for (b, spin), value in phi.items():
        for a in AXES:
            if a == b:
                continue
            target, sign = G[a][spin]
            pair = tuple(sorted((a, b)))
            add(out, (*pair, target), value * sign * (1 if a < b else -1))
    return dict(out)


def spatial_j(spinor):
    out = defaultdict(Fraction)
    for spin, value in spinor.items():
        for a in AXES:
            target, sign = G[a][spin]
            add(out, (a, target), value * sign)
    return dict(out)


def spatial_trace(phi):
    out = defaultdict(Fraction)
    for (a, spin), value in phi.items():
        target, sign = G[a][spin]
        add(out, target, value * sign)
    return dict(out)


def projector(w, coefficient=Fraction(1, 144)):
    t = spatial_tau(w)
    it = spatial_i(t)
    ijt = spatial_i(spatial_j(spatial_trace(t)))
    out = {key: Fraction(value) for key, value in w.items()}
    for key, value in it.items():
        out[key] = out.get(key, 0) - Fraction(1, 8) * value
    for key, value in ijt.items():
        out[key] = out.get(key, 0) + coefficient * value
    return {key: value for key, value in out.items() if value}


def main():
    source = {}
    for i in range(11):
        for a, b in itertools.combinations(range(11), 2):
            value = H(i, a, b, 1, 0).get(0, 0)
            if value:
                source[i, a, b] = value
    h1, h2, h3, _ = source_maps(source, {})
    w = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
         for key in set(h1) | set(h2) | set(h3)}
    w = {key: value for key, value in w.items() if value}
    assert len(w) == 18
    spatial = {key: value for key, value in w.items() if key[0] > 0}
    high = projector(spatial)
    assert len(spatial) == 9 and len(high) == 45
    assert not spatial_tau(high)
    assert projector(high) == high
    assert projector({(1, 2, 0): 1}, Fraction(0)) != projector({(1, 2, 0): 1})
    assert hook_return(high, 0, 0, 1, 10) == Fraction(-1400, 3)
    trace = Fraction(0)
    for a, b in itertools.combinations(AXES, 2):
        for spin in range(32):
            key = (a, b, spin)
            trace += projector({key: 1}).get(key, 0)
    assert trace == 1120
    covariance = 0
    for generator in itertools.combinations(AXES, 2):
        assert projector(act_w(spatial, generator)) == act_w(high, generator)
        covariance += 1
    assert covariance == 45
    result = {
        "passed": True,
        "momentum": "e0",
        "Spin10_module": "ker spatial gamma trace in Lambda2 R10 tensor S32 = 560+ plus 560-",
        "projector": "I -(1/8)i tau +(1/144)i j t tau; tau i=8I+j t; t j=10I",
        "spatial_basis_dimension": 1440,
        "projector_exact_trace": str(trace),
        "projector_rank": 1120,
        "all45_spatial_Lie_covariance_checks": covariance,
        "wrong_ijt_coefficient_mutation_detected": True,
        "source_descending_W_support": len(w),
        "source_descending_spatial_W_support": len(spatial),
        "projected_560_pair_support": len(high),
        "projected_560_pair_gamma_trace_zero": True,
        "constant_return_lambda_1_10": str(hook_return(high, 0, 0, 1, 10)),
        "scope": "A nonzero Spin10 560± channel in W and in the charge-indexed constant return. No fixed-charge A-to-A rank increment or full supercharge closure is claimed.",
        "input_sha256": {
            "source_descent": hashlib.sha256((BASE / "new_fermion1408_hook3_source_descent.json").read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(trace, covariance, len(high), result["constant_return_lambda_1_10"])


if __name__ == "__main__":
    main()
