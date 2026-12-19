#!/usr/bin/env python3
"""Independent raw-tensor replay of the hook H1-H2+H3 gauge identity."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA
from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import C, G, hook_return
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_hook3_source_descent.json"
VARIANCE = BASE / "new_fermion1408_hook_h3_variance.json"
OUT = BASE / "new_fermion1408_hook3_full_source_independent_audit.json"
PAIRS = tuple(itertools.combinations(range(11), 2))
GAMMA_I0 = [[product(G[i], G[0])[charge] for charge in range(32)] for i in range(11)]
GAMMA_AB = {(a, b): [product(G[a], G[b])[charge] for charge in range(32)]
            for a, b in PAIRS}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_combination(hook: dict, charge: int) -> dict:
    """Build H1-H2+H3 before gamma-trace projection."""
    out = defaultdict(int)
    for (i, a, b), value in hook.items():
        scale = ETA[a] * ETA[b] * value
        if i == 0:
            out[a, b, charge] += scale
        spin, sign = GAMMA_I0[i][charge]
        out[a, b, spin] -= scale * ETA[i] * sign
        if i != 0:
            spin, sign = GAMMA_AB[a, b][charge]
            out[0, i, spin] += scale * ETA[i] * sign
    return {key: value for key, value in out.items() if value}


def projected_zero(raw: dict) -> bool:
    """Check 180 P_1408(raw)=0 using an independently expanded trace."""
    trace = defaultdict(int)
    for (a, b, spin), value in raw.items():
        target, sign = G[a][spin]
        trace[b, target] += sign * value
        target, sign = G[b][spin]
        trace[a, target] -= sign * value
    scalar = defaultdict(int)
    for (a, spin), value in trace.items():
        target, sign = G[a][spin]
        scalar[target] += sign * value
    result = defaultdict(int)
    for key, value in raw.items():
        result[key] += 180 * value
    for a, b in PAIRS:
        for (v, spin), value in trace.items():
            if v != a and v != b:
                continue
            if v == b:
                target, sign = G[a][spin]
                result[a, b, target] -= 20 * ETA[a] * sign * value
            else:
                target, sign = G[b][spin]
                result[a, b, target] += 20 * ETA[b] * sign * value
        for spin, value in scalar.items():
            if not value:
                continue
            mid, sign = G[b][spin]
            target, sign2 = G[a][mid]
            result[a, b, target] += ETA[a] * ETA[b] * sign * sign2 * value
            mid, sign = G[a][spin]
            target, sign2 = G[b][mid]
            result[a, b, target] -= ETA[a] * ETA[b] * sign * sign2 * value
    return not any(result.values())


def main() -> None:
    producer = json.loads(PRODUCER.read_text())
    variance = json.loads(VARIANCE.read_text())
    assert producer["passed"] and variance["passed"]
    assert producer["exact_joint_KA_source_inputs"] == 32768
    checked = 0
    nontrivial_raw = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, _ = gauge_sources(epsilon, beta)
            for charge in range(32):
                raw = raw_combination(hook, charge)
                assert projected_zero(raw), (epsilon, beta, charge)
                nontrivial_raw += bool(raw)
                checked += 1
    assert checked == 32768 and nontrivial_raw
    nongauge = {}
    for i in range(11):
        for a, b in PAIRS:
            value = H(i, a, b, 1, 0).get(0, 0)
            if value:
                nongauge[i, a, b] = value
    raw = raw_combination(nongauge, 0)
    assert raw and not projected_zero(raw)
    # Independent projected-coordinate construction at one nongauge point.
    from p04_new_fermion1408_hook429_probe_v2 import projector
    witness = projector(raw)
    assert len(witness) == 18 and witness[0, 4, 8] == Fraction(-10, 3)
    assert hook_return(witness, 0, 0, 1, 10) == -800
    assert nongauge[0, 1, 10] == 10
    report = {
        "schema": "p04-new-fermion1408-hook3-full-source-independent-audit-v1",
        "passed": True,
        "all_charge_gauge_inputs_checked": checked,
        "nontrivial_raw_gauge_inputs": nontrivial_raw,
        "projector_identity": "180P(w)=180w-20 i tau(w)+i j tr(tau(w)); each gauge input is zero before division",
        "nongauge_source_support": len(nongauge),
        "nongauge_projected_support": len(witness),
        "nongauge_W_0_4_spin8": str(witness[0, 4, 8]),
        "nongauge_hook_return_lambda_1_10": "-800",
        "variance_receipt_sha256": sha(VARIANCE),
        "producer_receipt_sha256": sha(PRODUCER),
        "scope": "Complete displayed K_A source annihilation at p=e0, all 32 new charges, 32 X charges and 32 old gauge spinors; independently assembled raw H1-H2+H3 and trace projector. Typed global extension uses the separate Lorentz covariance receipt. This does not prove W gauge graph, return descent, chain closure or off-shell irreducibility."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), checked, nontrivial_raw)


if __name__ == "__main__":
    main()
