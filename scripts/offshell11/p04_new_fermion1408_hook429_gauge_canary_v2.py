#!/usr/bin/env python3
"""Gauge-descent counterexample for the single hook429-to-1408 channel."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import ETA, hook_return, projector, tau

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PROBE = BASE / "new_fermion1408_hook429_probe_v2.json"
SEPARATOR = BASE / "new_fermion1408_hook429_quotient_probe_v2.json"
OUT = BASE / "new_fermion1408_hook429_gauge_canary_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(PROBE.read_text())["passed"]
    assert json.loads(SEPARATOR.read_text())["passed"]
    gauge_charge, gauge_spin, new_charge, return_charge = 14, 0, 0, 0
    # This hook429 component is part of the *full* joint auxiliary gauge
    # generator X_14 Kpsi(e0)epsilon_0. Other A-copy components are present,
    # but the tested A->W map is zero on them.
    hook_component = {(a, b): H(0, a, b, 0, gauge_spin).get(gauge_charge, 0)
                      for a, b in itertools.combinations(range(11), 2)}
    hook_component = {key: value for key, value in hook_component.items() if value}
    assert hook_component == {(0, 2): -27, (1, 2): -20}
    source_w = {(a, b, new_charge): ETA[a] * ETA[b] * value
                for (a, b), value in hook_component.items()}
    projected = projector(source_w)
    assert projected and all(value == 0 for row in tau(projected) for value in row)
    target_hook = hook_return(projected, return_charge, 0, 1, 2)
    assert target_hook == Fraction(-5360, 9)
    # The return map has output only in hook429. The exact separator
    # lambda=H(0;12)-20 form3_X0(0,1,2) therefore evaluates to target_hook.
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "candidate": "A_hook429 -> W1408 via P1408(p^i A_{i,ab}epsilon) -> A_hook429 via C Gamma_i and integral Young projector",
        "joint_KA_generator": {"X_charge": gauge_charge, "old_gauge_spinor": gauge_spin,
                                "hook429_i0_component": {str(k): v for k, v in hook_component.items()}},
        "new_charge": new_charge,
        "return_charge": return_charge,
        "projected_W1408_nonzero_terms": len(projected),
        "target_separator": "lambda=H_429(0;12)-20 form165_X0(0,1,2), exactly zero on joint K_A",
        "target_lambda_value": str(target_hook),
        "deduction": "This single source/return channel does not descend to A/K_A: one true joint-gauge generator maps to a class with nonzero lambda. Other A-to-W1408 channels or compensators could cancel this residual.",
        "scope": "Candidate-specific gauge obstruction, not a no-go for the full 20-dimensional A-to-W1408 degree-one Hom family or for 1408 as an auxiliary fermion.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (PROBE, SEPARATOR,
                                       ROOT / "scripts/offshell11/p04_aux429_projector.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(hook_component, target_hook)


if __name__ == "__main__":
    main()
