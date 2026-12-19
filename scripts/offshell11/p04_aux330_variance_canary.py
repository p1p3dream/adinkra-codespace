#!/usr/bin/env python3
"""Exact Lorentz-generator covariance controls for the 330 auxiliary maps."""

from __future__ import annotations

import hashlib
import json
import os
import random
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import (ETA, IDENTITY, ORDERS, TRIPLES,
                                           gamma_data, source_coefficients, word)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_aux330_composition_20261031/variance_canary.json"
TRIPLE_INDEX = {tri: i for i, tri in enumerate(TRIPLES)}
F_DUAL = bool(int(os.environ.get("P04_AUX_F_DUAL", "0")))
A_DUAL = bool(int(os.environ.get("P04_AUX_A_DUAL", "1")))
P_DUAL = bool(int(os.environ.get("P04_AUX_P_DUAL", "0")))


def add(out, key, value):
    out[key] += value
    if not out[key]:
        del out[key]


def vector_action(a, b, c, dual=False):
    if c == a:
        return [(b, -2 * (ETA[b] if dual else ETA[a]))]
    if c == b:
        return [(a, 2 * (ETA[a] if dual else ETA[b]))]
    return []


def form_action(a, b, tri):
    out = defaultdict(int)
    for pos, c in enumerate(tri):
        for target, factor in vector_action(a, b, c, A_DUAL):
            seq = list(tri)
            seq[pos] = target
            if len(set(seq)) < 4:
                continue
            sign = -1 if sum(seq[i] > seq[j] for i in range(4)
                             for j in range(i + 1, 4)) % 2 else 1
            add(out, tuple(sorted(seq)), factor * sign)
    return dict(out)


def spin_action(gamma, a, b, s):
    return product(gamma[a], gamma[b])[s]


def x_vector(charge, gamma, kind, beta, v, s):
    out = {}
    for j, got_beta, value in source_coefficients(charge, gamma, kind, v, s):
        if got_beta == beta and value:
            out[TRIPLES[j]] = value
    return out


def y_vector(gamma, order, alpha, tri, p):
    out = defaultdict(int)
    for u in range(11):
        factors = {"A": word(gamma, tri), "p": gamma[p], "u": gamma[u]}
        action = IDENTITY
        for factor in order:
            action = product(action, factors[factor])
        t, sign = action[alpha]
        add(out, (u, t), ETA[u] * ETA[tri[0]] * ETA[tri[1]] * ETA[tri[2]] * ETA[tri[3]] * sign)
    return dict(out)


def test_x(charge, gamma, kind, a, b, beta, v, s):
    source = x_vector(charge, gamma, kind, beta, v, s)
    lhs = defaultdict(int)
    for tri, x in source.items():
        for newtri, factor in form_action(a, b, tri).items():
            add(lhs, newtri, x * factor)
    rhs = defaultdict(int)
    target, factor = spin_action(gamma, a, b, beta)
    for tri, x in x_vector(charge, gamma, kind, target, v, s).items():
        add(rhs, tri, factor * x)
    for newv, factor in vector_action(a, b, v, F_DUAL):
        for tri, x in x_vector(charge, gamma, kind, beta, newv, s).items():
            add(rhs, tri, factor * x)
    target, factor = spin_action(gamma, a, b, s)
    for tri, x in x_vector(charge, gamma, kind, beta, v, target).items():
        add(rhs, tri, factor * x)
    return dict(lhs) == dict(rhs), dict(lhs), dict(rhs)


def test_y(gamma, order, a, b, alpha, tri, p):
    source = y_vector(gamma, order, alpha, tri, p)
    lhs = defaultdict(int)
    for (u, s), x in source.items():
        for newu, factor in vector_action(a, b, u, F_DUAL):
            add(lhs, (newu, s), factor * x)
        target, factor = spin_action(gamma, a, b, s)
        add(lhs, (u, target), factor * x)
    rhs = defaultdict(int)
    target, factor = spin_action(gamma, a, b, alpha)
    for key, x in y_vector(gamma, order, target, tri, p).items():
        add(rhs, key, factor * x)
    for newtri, factor in form_action(a, b, tri).items():
        for key, x in y_vector(gamma, order, alpha, newtri, p).items():
            add(rhs, key, factor * x)
    for newp, factor in vector_action(a, b, p, P_DUAL):
        for key, x in y_vector(gamma, order, alpha, tri, newp).items():
            add(rhs, key, factor * x)
    return dict(lhs) == dict(rhs), dict(lhs), dict(rhs)


def main():
    gamma, charge = gamma_data()
    rng = random.Random(3302026)
    x_checks = 0
    y_checks = 0
    first_bad = None
    for a, b in combinations(range(11), 2):
        samples = [(0, (0, 1, 2, 3), 0, 0), (1, (1, 3, 5, 7), 4, 7)]
        samples += [(rng.randrange(32), TRIPLES[rng.randrange(330)],
                     rng.randrange(11), rng.randrange(32)) for _ in range(12)]
        for alpha, tri, p, s in samples:
            for kind in (0, 1):
                ok, lhs, rhs = test_x(charge, gamma, kind, a, b, alpha, p, s)
                x_checks += 1
                if not ok and first_bad is None:
                    first_bad = ("X", kind, a, b, alpha, tri, p, s, lhs, rhs)
            for order in ORDERS:
                ok, lhs, rhs = test_y(gamma, order, a, b, alpha, tri, p)
                y_checks += 1
                if not ok and first_bad is None:
                    first_bad = ("Y", order, a, b, alpha, tri, p, s, lhs, rhs)
    full_boost_x = 0
    full_boost_y = 0
    if "--full-boost" in sys.argv:
        a, b = 0, 1
        for beta in range(32):
            for v in range(11):
                for s in range(32):
                    for kind in (0, 1):
                        ok, lhs, rhs = test_x(charge, gamma, kind, a, b, beta, v, s)
                        full_boost_x += 1
                        if not ok and first_bad is None:
                            first_bad = ("full-X", kind, a, b, beta, v, s, lhs, rhs)
        for alpha in range(32):
            for tri in TRIPLES:
                for p in range(11):
                    for order in ORDERS:
                        ok, lhs, rhs = test_y(gamma, order, a, b, alpha, tri, p)
                        full_boost_y += 1
                        if not ok and first_bad is None:
                            first_bad = ("full-Y", order, a, b, alpha, tri, p, lhs, rhs)
    result = {"passed": first_bad is None,
              "X_checks": x_checks, "Y_checks": y_checks,
              "coordinate_representation": {"old_vector_spinor_dual_vector": F_DUAL,
                                            "auxiliary_fourform_dual": A_DUAL,
                                            "momentum_dual_vector": P_DUAL},
              "all_55_Lorentz_generators_including_10_boosts": True,
              "full_J01_X_domain_checks": full_boost_x,
              "full_J01_Y_domain_checks": full_boost_y,
              "first_bad": str(first_bad)[:1000] if first_bad else None,
              "input_sha256": {
                  "scripts/offshell11/p04_aux330_composition_screen.py": hashlib.sha256(
                      (ROOT / "scripts/offshell11/p04_aux330_composition_screen.py").read_bytes()).hexdigest()
              },
              "scope": "All 55 generators sampled; with --full-boost, exhaustive J01 basis on both X and all six Y. Spatial conjugacy gives a generator set, not a separate full basis check for every boost."}
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(result["passed"], x_checks, y_checks, result["first_bad"])


if __name__ == "__main__":
    main()
