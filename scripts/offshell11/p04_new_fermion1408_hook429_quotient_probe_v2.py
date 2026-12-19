#!/usr/bin/env python3
"""Exact joint-K_A separator for the first 1408 hook429 matrix element."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, gamma_data, word
from p04_aux429_projector import H

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PROBE = BASE / "new_fermion1408_hook429_probe_v2.json"
OUT = BASE / "new_fermion1408_hook429_quotient_probe_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    probe = json.loads(PROBE.read_text())
    assert probe["passed"] and probe["return_exact_value"] == "320/9"
    G, C = gamma_data()
    c_twoform = product(C, word(G, (1, 2)))
    checked = 0
    mutation_detected = False
    for epsilon in range(32):
        hook = H(0, 1, 2, 0, epsilon)
        beta_form, sign_form = c_twoform[epsilon]
        for beta in range(32):
            form = ETA[0] * sign_form if beta == beta_form else 0
            hook_value = hook.get(beta, 0)
            assert hook_value == 20 * form
            checked += 1
            mutation_detected |= hook_value != 19 * form
    assert checked == 1024 and mutation_detected
    source_value = Fraction(2)
    target_value = Fraction(probe["return_exact_value"])
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "functional": "lambda(A)=hook429_H(0;12)-20 form165_X0(0,1,2)",
        "joint_KA_annihilation": "For every beta,epsilon, H_beta(0;12,Kpsi(e0)epsilon)=20 form3_X0_beta(0,1,2,Kpsi(e0)epsilon), both proportional to C Gamma_12.",
        "exact_charge_gauge_cells": checked,
        "source_pure_hook_lambda": str(source_value),
        "target_pure_hook_lambda": str(target_value),
        "mutation_20_to_19_detected": mutation_detected,
        "deduction": "The displayed pure-hook source and target vectors are individually nonzero classes in A/K_A at e0. This does not show the proposed A-to-W1408 map descends on every K_A generator or that its composition defines a quotient endomorphism.",
        "scope": "One exact quotient separator and one nonzero 1408-mediated ambient matrix element, not a rank increment of the intrinsic A-to-A quotient map.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (PROBE, ROOT / "scripts/offshell11/p04_aux429_projector.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, source_value, target_value)


if __name__ == "__main__":
    main()
