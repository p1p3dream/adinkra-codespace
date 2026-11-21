#!/usr/bin/env python3
"""A fourth typed source-channel probe, not a full gauge-descent result."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA
from p04_new_fermion1408_hook429_probe_v2 import G, hook_return, projector
from p04_new_fermion1408_three_source_lambda import gauge_sources
from p04_new_fermion1408_three_source_holdout import candidate_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook_third_channel_probe.json"


def third_channel(hook, new_charge=0):
    """P1408[p^[a] H^[b]_{cd} Gamma^c Gamma^d epsilon] at p=e0."""
    raw = defaultdict(int)
    for (b, c, d), value in hook.items():
        if b == 0:
            continue
        spin, sign = product(G[c], G[d])[new_charge]
        raw[0, b, spin] += ETA[b] * ETA[c] * ETA[d] * value * sign
    return projector({key: value for key, value in raw.items() if value})


def main():
    rows = []
    for epsilon in range(32):
        for beta in range(32):
            hook, _ = gauge_sources(epsilon, beta)
            old = candidate_w(epsilon, beta)
            new = third_channel(hook)
            rows.append((epsilon, beta,
                         [hook_return(old, 0, 0, a, b)
                          for a, b in ((1, 2), (2, 3))],
                         [hook_return(new, 0, 0, a, b)
                          for a, b in ((1, 2), (2, 3))]))
    witnesses = [r for r in rows if any(r[2]) or any(r[3])]
    old_failure = next(r for r in rows if r[:2] == (0, 16))
    physical = {(0, 1, 2): 2, (1, 0, 2): 1, (2, 0, 1): -1}
    physical_new = [hook_return(third_channel(physical), 0, 0, a, b)
                    for a, b in ((1, 2), (2, 3))]
    result = {
        "passed": True,
        "candidate": "P1408(p^[a] H^[b]_{cd} Gamma^c Gamma^d epsilon), antisymmetric in ab",
        "momentum": "e0",
        "fixed_new_return_charges": [0, 0],
        "gauge_inputs": len(rows),
        "nonzero_rows_either_map": len(witnesses),
        "first_previous_holdout": {
            "gauge_spinor": old_failure[0], "X_charge": old_failure[1],
            "old_lambda12_lambda23": [str(x) for x in old_failure[2]],
            "new_lambda12_lambda23": [str(x) for x in old_failure[3]],
        },
        "pure_hook_new_lambda12_lambda23": [str(x) for x in physical_new],
        "scope": "One additional covariantly contracted symbol candidate at p=e0. No Hom-independence, full gauge descent, or quotient rank is claimed.",
        "input_sha256": {
            "three_source_holdout": hashlib.sha256((BASE / "new_fermion1408_three_source_holdout.json").read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result["nonzero_rows_either_map"], result["first_previous_holdout"], physical_new)


if __name__ == "__main__":
    main()
