#!/usr/bin/env python3
"""Typed mixed-momentum and null holdouts for the constrained 275 gauge graph."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as aa
from p04_aux65_composition_screen import ETA, gamma_data
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "hook_stf54_275_curve_covariance.json"


def source(p, h, wrong_vector_metric=False):
    def value(a, b):
        return h.get(tuple(sorted((a, b))), 0)
    out = {}
    for v in range(11):
        for d in range(11):
            z = value(v, d)
            if not z:
                continue
            for c, pc in p.items():
                # The archived projected_hook_basis includes one ETA[v]; the
                # source h is covariant and requires its own raising bridge.
                scale = z * pc * ETA[c] * (1 if wrong_vector_metric else ETA[v])
                for key, coefficient in projected_hook_basis(v, c, d).items():
                    out[key] = out.get(key, 0) + scale * coefficient
    return {key: z for key, z in out.items() if z}


def hook_return(p, hook, alpha, gamma):
    out = np.zeros(352, dtype=np.int64)
    for (v, a, b), value in hook.items():
        metric = ETA[v] * ETA[a] * ETA[b]
        for q, order in enumerate(gate.HOOK_ORDERS):
            c = int(aa.OLD_COEFF[q] * 160)
            if not c:
                continue
            for u in range(11):
                for axis, pa in p.items():
                    factors = {"A": gate.word(gamma, (a, b)), "i": gamma[v],
                               "p": gamma[axis], "u": gamma[u]}
                    action = gate.IDENTITY
                    for letter in order:
                        action = gate.product(action, factors[letter])
                    spin, sign = action[alpha]
                    out[32 * u + spin] += c * value * metric * ETA[u] * pa * sign
    return out


def compensator_return(p, h, alpha, gamma, wrong_metric=False):
    s = sum(ETA[a] * pa * pa for a, pa in p.items())
    out = np.zeros(352, dtype=np.int64)
    for (u, b), value in h.items():
        # On p.h=tr(h)=0, STF(p_cov symmetric-product h) is already tracefree,
        # and T_uab p^a Gamma^b = s h^{ub} Gamma_b.
        z = s * value * (1 if wrong_metric else ETA[u] * ETA[b])
        for x, y in ((u, b), (b, u)) if u != b else ((u, b),):
            zz = s * value * (1 if wrong_metric else ETA[x] * ETA[y])
            spin, sign = gamma[y][alpha]
            out[32 * x + spin] += zz * sign
    return out


def main():
    gamma, _ = gamma_data()
    cases = [
        ("timelike_e0", {0: 1}, {(1, 2): 1}),
        ("spacelike_e2", {2: 1}, {(1, 3): 1}),
        ("boost_transverse", {0: 5, 1: 4}, {(2, 3): 1}),
        ("boost_mixed", {0: 5, 1: 4}, {(0, 2): 4, (1, 2): -5}),
        ("boost_diagonal", {0: 5, 1: 4}, {(0, 0): 16, (0, 1): -20,
                                         (1, 1): 25, (2, 2): -9}),
        ("null_mixed", {0: 1, 1: 1}, {(0, 2): 1, (1, 2): -1}),
        ("null_longitudinal", {0: 1, 1: 1}, {(0, 0): 1, (0, 1): -1,
                                            (1, 1): 1}),
    ]
    checks = []
    total = 0
    wrong_source_detected = False
    wrong_return_detected = False
    for name, p, h in cases:
        def hv(a, b):
            return h.get(tuple(sorted((a, b))), 0)
        assert sum(ETA[a] * hv(a, a) for a in range(11)) == 0
        assert all(sum(p.get(a, 0) * hv(a, b) for a in range(11)) == 0
                   for b in range(11))
        hook = source(p, h)
        nonzero = 0
        for alpha in range(32):
            old = hook_return(p, hook, alpha, gamma)
            new = compensator_return(p, h, alpha, gamma)
            assert not np.any(old + 5040 * new), (name, alpha)
            total += 352
            nonzero += int(np.count_nonzero(old))
            if name == "boost_mixed" and alpha == 0:
                bad_source = hook_return(p, source(p, h, True), alpha, gamma)
                wrong_source_detected = bool(np.any(bad_source + 5040 * new))
                bad_return = compensator_return(p, h, alpha, gamma, True)
                wrong_return_detected = bool(np.any(old + 5040 * bad_return))
        checks.append({"case": name, "p_squared": sum(ETA[a] * pa * pa for a, pa in p.items()),
                       "source_hook_terms": len(hook), "nonzero_old_return_cells": nonzero,
                       "zero_cells": 32 * 352})
    assert total == 78848 and wrong_source_detected and wrong_return_detected
    result = {
        "passed": True,
        "cases": checks,
        "total_zero_old_fermion_cells": total,
        "relative_coefficient": 5040,
        "source_variance": "p_cov in hook two-form slot, h lower with explicit raised vector bridge; archived projector has its own vector metric",
        "return_variance": "Frozen Y uses p^a Gamma_a; 275 uses h^{ub}=eta_u eta_b h_ub and s=p^2",
        "wrong_source_vector_metric_mutation_detected": wrong_source_detected,
        "wrong_275_return_metric_mutation_detected": wrong_return_detected,
        "polynomial_identity_boundary": "Natural Spin11 tensor maps plus the complete e0 transverse STF54 equality imply the same polynomial identity on nonnull p. The rank11 contraction at both orbit representatives makes the 54-dimensional parameter kernel a vector bundle on p!=0, so its nonnull locus is dense and the identity extends to null. The listed null samples are direct holdouts. Global finite generators/syzygies over Q[p] are not supplied.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(total, checks)


if __name__ == "__main__":
    main()
