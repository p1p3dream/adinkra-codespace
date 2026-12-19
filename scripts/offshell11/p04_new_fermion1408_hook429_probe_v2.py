#!/usr/bin/env python3
"""Exact 1408 gamma-trace projector and first hook429 composition probe."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, gamma_data
from p04_aux330_variance_canary import vector_action, spin_action

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook429_probe_v2.json"
G, C = gamma_data()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tau(w):
    out = [[0] * 32 for _ in range(11)]
    for (a, b, spin), value in w.items():
        target, sign = G[a][spin]
        out[b][target] += sign * value
        target, sign = G[b][spin]
        out[a][target] -= sign * value
    return out


def spin_trace(phi):
    out = [0] * 32
    for a in range(11):
        for spin, value in enumerate(phi[a]):
            if value:
                target, sign = G[a][spin]
                out[target] += sign * value
    return out


def j(spinor):
    out = [[0] * 32 for _ in range(11)]
    for a in range(11):
        for spin, value in enumerate(spinor):
            if value:
                target, sign = G[a][spin]
                out[a][target] += ETA[a] * sign * value
    return out


def inclusion(phi):
    out = {}
    for a, b in itertools.combinations(range(11), 2):
        row = [0] * 32
        for spin, value in enumerate(phi[b]):
            if value:
                target, sign = G[a][spin]
                row[target] += ETA[a] * sign * value
        for spin, value in enumerate(phi[a]):
            if value:
                target, sign = G[b][spin]
                row[target] -= ETA[b] * sign * value
        for spin, value in enumerate(row):
            if value:
                out[a, b, spin] = value
    return out


def projector(w):
    t = tau(w)
    i = inclusion(t)
    ij = inclusion(j(spin_trace(t)))
    out = {key: Fraction(value) for key, value in w.items()}
    for key, value in i.items():
        out[key] = out.get(key, 0) - Fraction(value, 9)
    for key, value in ij.items():
        out[key] = out.get(key, 0) + Fraction(value, 180)
    return {key: value for key, value in out.items() if value}


def val(w, a, b, spin):
    if a == b:
        return 0
    return w.get((a, b, spin), 0) if a < b else -w.get((b, a, spin), 0)


def source_boost_canary(use_metric):
    # Ambient dual V* tensor Lambda2 V* basis; restriction to the hook is
    # equivariant. The single boost J01 detects the missing form-slot metric.
    generator = (0, 1)
    tensor = {(0, 0, 2): 1}
    momentum, spin = 0, 0

    def source(raw, p, s):
        out = defaultdict(int)
        for (i, a, b), value in raw.items():
            if i == p:
                out[a, b, s] += value * (ETA[a] * ETA[b] if use_metric else 1)
        return {key: value for key, value in out.items() if value}

    def act_target(raw):
        out = defaultdict(int)
        for (a, b, s), value in raw.items():
            for target, factor in vector_action(*generator, a, False):
                if target != b:
                    key = (min(target, b), max(target, b), s)
                    out[key] += value * factor * (1 if target < b else -1)
            for target, factor in vector_action(*generator, b, False):
                if a != target:
                    key = (min(a, target), max(a, target), s)
                    out[key] += value * factor * (1 if a < target else -1)
            target, factor = spin_action(G, *generator, s)
            out[a, b, target] += value * factor
        return {key: value for key, value in out.items() if value}

    acted_source = defaultdict(int)
    for (i, a, b), value in tensor.items():
        for target, factor in vector_action(*generator, i, True):
            acted_source[target, a, b] += value * factor
        for target, factor in vector_action(*generator, a, True):
            if target != b:
                key = (i, min(target, b), max(target, b))
                acted_source[key] += value * factor * (1 if target < b else -1)
        for target, factor in vector_action(*generator, b, True):
            if a != target:
                key = (i, min(a, target), max(a, target))
                acted_source[key] += value * factor * (1 if a < target else -1)
    rhs = defaultdict(int)
    for key, value in source({key: value for key, value in acted_source.items() if value},
                             momentum, spin).items():
        rhs[key] += value
    for target, factor in vector_action(*generator, momentum, False):
        for key, value in source(tensor, target, spin).items():
            rhs[key] += factor * value
    target, factor = spin_action(G, *generator, spin)
    for key, value in source(tensor, momentum, target).items():
        rhs[key] += factor * value
    return act_target(source(tensor, momentum, spin)) == {
        key: value for key, value in rhs.items() if value}


def hook_return(w, charge, i, a, b):
    # Integral tracefree Young projector used by the archived 429 source.
    # For i,a,b all distinct, its trace correction is exactly zero.
    assert len({i, a, b}) == 3
    def raw(vector, x, y):
        pair = product(C, G[vector])
        return sum(sign * ETA[x] * ETA[y] * val(w, x, y, spin)
                   for spin, (beta, sign) in enumerate(pair) if beta == charge)
    return 20 * raw(i, a, b) - 10 * raw(a, b, i) - 10 * raw(b, i, a)


def main():
    inventory = json.loads((BASE / "new_fermion_rep_independent_audit.json").read_text())
    assert inventory["passed"]
    hook = inventory["Hom_rows"]["hook2"]
    assert hook["constant_Hom"]["gamma_traceless_twoform_spinor1408"] == 1
    assert hook["momentum_linear_Hom"]["gamma_traceless_twoform_spinor1408"] == 3
    assert source_boost_canary(True)
    assert not source_boost_canary(False)
    # Exact algebra: tau i = 9 I + j t, with t j = 11 I.
    # Its eigenvalues on 320 and 32 are 9 and 20, so tau is surjective.
    tau_i_checks = 0
    for vector in range(11):
        for spin in range(32):
            phi = [[int(a == vector and s == spin) for s in range(32)]
                   for a in range(11)]
            left = tau(inclusion(phi))
            right_jt = j(spin_trace(phi))
            assert all(left[a][s] == 9 * phi[a][s] + right_jt[a][s]
                       for a in range(11) for s in range(32))
            tau_i_checks += 1
    projected_basis = 0
    projector_trace = Fraction(0)
    for a, b in itertools.combinations(range(11), 2):
        for spin in range(32):
            basis = {(a, b, spin): 1}
            projected = projector(basis)
            assert all(value == 0 for row in tau(projected) for value in row)
            projector_trace += projected.get((a, b, spin), 0)
            projected_basis += 1
    assert projected_basis == 1760 and projector_trace == 1408
    for a, spin in ((0, 0), (1, 17), (7, 31)):
        phi = [[int(v == a and s == spin) for s in range(32)] for v in range(11)]
        assert not projector(inclusion(phi))
    # Concrete hook429 source: A_{0,12}=2, A_{1,02}=1, A_{2,01}=-1.
    # Antisymmetry in the last two indices, cyclic sum and metric trace
    # make this an integral hook tensor. At p=e0, contraction of its first
    # index gives W_{12}=2 epsilon_0.
    source_hook = {(0, 1, 2): 2, (1, 0, 2): 1, (2, 0, 1): -1}
    assert source_hook[(0, 1, 2)] - source_hook[(1, 0, 2)] + source_hook[(2, 0, 1)] == 0
    # A is dual in its two-form slots; raise them before projecting to the
    # primal two-form-spinor W. Here both slots are spatial, so the factor
    # happens to be +1, but it matters for gauge inputs with a time slot.
    input_w = {(1, 2, 0): ETA[1] * ETA[2] * source_hook[(0, 1, 2)]}
    projected = projector(input_w)
    assert projected and all(value == 0 for row in tau(projected) for value in row)
    output = hook_return(projected, 0, 0, 1, 2)
    assert output == Fraction(320, 9)
    unprojected_output = hook_return(input_w, 0, 0, 1, 2)
    assert output != unprojected_output
    result = {
        "passed": True,
        "representation": "W1408=ker tau in Lambda2 V tensor S",
        "gamma_trace": "tau(W)_b=sum_a Gamma_a W_ab",
        "right_inclusion": "i(phi)_ab=eta_a Gamma_a phi_b - eta_b Gamma_b phi_a",
        "operator_identity": "tau i = 9 I + j t, t j=11 I; eigenvalues 9 on W320 and 20 on S32",
        "projector": "P1408 = I - (1/9)i tau + (1/180)i j t tau",
        "tau_i_basis_checks": tau_i_checks,
        "projected_Lambda2S_basis_checks": projected_basis,
        "projector_exact_trace": str(projector_trace),
        "projector_rank": 1408,
        "source_hook429": {"A_0_12": 2, "A_1_02": 1, "A_2_01": -1,
                            "momentum": "e0", "charge_spinor": 0},
        "projected_source_nonzero_terms": len(projected),
        "return": "C Gamma_i contraction followed by integral hook429 Young/trace projector",
        "variance_bridge": "A hook coordinates dual; W two-form slots primal. Raise A two-form indices with eta_a eta_b before P1408; lower W slots with eta_a eta_b before Young return. Exact J01 source canary distinguishes this from raw index equality.",
        "source_J01_metric_bridge_canary": True,
        "source_J01_missing_metric_mutation_detected": True,
        "return_charge": 0,
        "return_hook_coordinate": "(i,a,b)=(0,1,2)",
        "return_exact_value": str(output),
        "unprojected_mutation_value": str(unprojected_output),
        "scope": "Explicit nonzero hook429-to-W1408-to-hook429 matrix element at p=e0 with exact gamma-trace projection. It is not an A/K_A quotient rank, gauge descent, simultaneous P04 correction, or full closure witness.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (BASE / "new_fermion_rep_independent_audit.json",
                                       ROOT / "scripts/offshell11/p04_aux429_projector.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(projected_basis, projector_trace, len(projected), output)


if __name__ == "__main__":
    main()
