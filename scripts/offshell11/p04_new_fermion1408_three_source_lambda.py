#!/usr/bin/env python3
"""Three-source corrected 1408 gauge-kernel and physical lambda probe."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, word
from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import G, C, hook_return, projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_three_source_lambda.json"
PAIRS = list(itertools.combinations(range(11), 2))
SPATIAL_PAIRS = list(itertools.combinations(range(1, 11), 2))
CG = {pair: product(C, word(G, pair)) for pair in SPATIAL_PAIRS}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def output(source, kind, new_charge=0, return_charge=0):
    w = defaultdict(int)
    for (i, a, b), value in source.items():
        if kind in ("hook_contract", "form_contract"):
            if i == 0:
                w[a, b, new_charge] += ETA[a] * ETA[b] * value
        elif kind == "hook_gamma":
            target, sign = product(G[i], G[0])[new_charge]
            w[a, b, target] += ETA[a] * ETA[b] * ETA[i] * value * sign
        else:
            raise ValueError(kind)
    projected = projector({key: value for key, value in w.items() if value})
    return hook_return(projected, return_charge, 0, 1, 2)


def gauge_sources(epsilon, beta):
    hook = {(i, a, b): H(i, a, b, 0, epsilon).get(beta, 0)
            for i in range(11) for a, b in PAIRS}
    hook = {key: value for key, value in hook.items() if value}
    form = {}
    for a, b in SPATIAL_PAIRS:
        target, sign = CG[a, b][epsilon]
        if target != beta:
            continue
        value = ETA[0] * sign
        for triple in itertools.permutations((0, a, b)):
            parity = sum(triple[i] > triple[j] for i in range(3)
                         for j in range(i + 1, 3))
            i, j, k = triple
            if j < k:
                form[i, j, k] = value * (-1 if parity % 2 else 1)
    return hook, form


def main():
    assert json.loads((BASE / "new_fermion1408_return_variance_v2.json").read_text())["passed"]
    rows = []
    coefficients = [Fraction(1), Fraction(-9, 10), Fraction(7)]
    nonzero_rows = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, form = gauge_sources(epsilon, beta)
            row = [output(hook, "hook_contract"),
                   output(hook, "hook_gamma"),
                   output(form, "form_contract")]
            rows.append((epsilon, beta, row))
            nonzero_rows += bool(any(row))
            assert sum(x * y for x, y in zip(coefficients, row)) == 0
    assert len(rows) == 1024 and nonzero_rows == 32
    first = next(row for epsilon, beta, row in rows if (epsilon, beta) == (0, 14))
    second = next(row for epsilon, beta, row in rows if (epsilon, beta) == (16, 30))
    assert first == [Fraction(-5360, 9), Fraction(-800), Fraction(-160, 9)]
    assert second == [Fraction(1040, 9), Fraction(800, 3), Fraction(160, 9)]
    minor = first[0] * second[1] - first[1] * second[0]
    assert minor != 0
    physical_hook = {(0, 1, 2): 2, (1, 0, 2): 1, (2, 0, 1): -1}
    physical = [output(physical_hook, "hook_contract"),
                output(physical_hook, "hook_gamma"), Fraction(0)]
    assert physical == [Fraction(320, 9), Fraction(160, 3), Fraction(0)]
    physical_result = sum(x * y for x, y in zip(coefficients, physical))
    assert physical_result == Fraction(-112, 9)
    mutation = [Fraction(1), Fraction(-4, 5), Fraction(7)]
    assert sum(x * y for x, y in zip(mutation, first)) != 0
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "new_charge": 0,
        "return_charge": 0,
        "source_channels": [
            "hook429 H1: P1408(eta_a eta_b p^i H_iab epsilon)",
            "hook429 H2: P1408(eta_a eta_b eta_i H_iab Gamma_i Gamma(p) epsilon)",
            "form165-X0 F1: P1408(eta_a eta_b p^i A_iab epsilon)",
        ],
        "target_separator": "lambda=H429(0;12)-20 form165-X0(0,1,2)",
        "joint_gauge_cells": 1024,
        "nonzero_gauge_rows": nonzero_rows,
        "two_independent_rows": [
            {"gauge_spinor": 0, "X_charge": 14, "values": [str(x) for x in first]},
            {"gauge_spinor": 16, "X_charge": 30, "values": [str(x) for x in second]},
        ],
        "rank": 2,
        "exact_rank_two_minor": str(minor),
        "gauge_kernel_coefficient_vector": [str(x) for x in coefficients],
        "all_gauge_separator_residuals_zero": True,
        "pure_hook_source_lambda": "2",
        "pure_hook_three_channel_output": [str(x) for x in physical],
        "pure_hook_kernel_output_lambda": str(physical_result),
        "coefficient_mutation_detected": True,
        "scope": "Positive fixed-charge, one-separator necessary quotient screen only. Does not establish full A-to-W1408 gauge descent, W1408 gauge graph, all return charges, or intrinsic A-to-A rank. Full 20D source Hom remains open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (BASE / "new_fermion1408_hook429_probe_v2.json",
                                       BASE / "new_fermion1408_return_variance_v2.json",
                                       ROOT / "scripts/offshell11/p04_aux429_projector.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(nonzero_rows, minor, physical_result)


if __name__ == "__main__":
    main()
