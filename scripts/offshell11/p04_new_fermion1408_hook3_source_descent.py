#!/usr/bin/env python3
"""Full charge/gauge exact source descent for the hook H1-H2+H3 channel."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import hook_return
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook3_source_descent.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    prior = json.loads((BASE / "new_fermion1408_hook3_form1_gauge_rank.json").read_text())
    assert prior["passed"] and prior["gauge_kernel"] == ["1", "-1", "1", "0"]
    gauge = [gauge_sources(epsilon, beta)[0]
             for epsilon in range(32) for beta in range(32)]
    checked = 0
    mutation_detected = False
    for charge in range(32):
        for hook in gauge:
            h1, h2, h3, _ = source_maps(hook, {}, charge)
            for key in set(h1) | set(h2) | set(h3):
                assert h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0) == 0
            if h3:
                mutation_detected = True
            checked += 1
    assert checked == 32 * 32 * 32 and mutation_detected

    nongauge = {}
    for i in range(11):
        for a in range(11):
            for b in range(a + 1, 11):
                value = H(i, a, b, 1, 0).get(0, 0)
                if value:
                    nongauge[i, a, b] = value
    h1, h2, h3, _ = source_maps(nongauge, {}, 0)
    witness = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
               for key in set(h1) | set(h2) | set(h3)}
    witness = {key: value for key, value in witness.items() if value}
    assert len(witness) == 18 and witness[0, 4, 8] == Fraction(-10, 3)
    assert nongauge[0, 1, 10] == 10
    output_lambda = hook_return(witness, 0, 0, 1, 10)
    assert output_lambda == -800

    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "source_map": "hook429 H1-H2+H3 into W1408, zero on all other auxiliary copies",
        "new_charges": 32,
        "X_charges": 32,
        "old_gauge_spinors": 32,
        "exact_joint_KA_source_inputs": checked,
        "all_W1408_residual_coordinates_zero": True,
        "H3_sign_mutation_detected": mutation_detected,
        "nongauge_source": "hook429 H(i,a,b,v=1,s=0) coefficient beta=0",
        "nongauge_W1408_support": len(witness),
        "nongauge_W1408_coordinate_0_4_spin8": str(witness[0, 4, 8]),
        "nongauge_source_lambda_1_10": "10",
        "constant_hook_return_output_lambda_1_10": str(output_lambda),
        "deduction": "At e0, the complete H1-H2+H3 source map annihilates the displayed joint K_A exactly for every charge and gauge-spinor generator, but is not the zero map on A. Covariant polynomial extension requires the already typed source maps and the exact X/Kpsi presentation.",
        "scope": "Source descent only. Constant W1408 return gauge graph, A-to-A rank, and full supercharge closure remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (BASE / "new_fermion1408_hook3_form1_gauge_rank.json",
                          BASE / "new_fermion1408_hook_h3_variance.json",
                          ROOT / "scripts/offshell11/p04_aux429_projector.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, len(witness), witness[0, 4, 8])


if __name__ == "__main__":
    main()
