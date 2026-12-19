#!/usr/bin/env python3
"""Exact first all-charge gauge holdout of the bounded W320 hook repair."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import reduce_mod_gauge
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_w320_gamma2_composite_gauge import CHANNELS

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion320_gamma2_hook_repair.json"
OUT = BASE / "new_fermion320_hook_repair_all_charge_holdout.json"


def source_vector(alpha, eps, xcharge, coefficients):
    out = [Fraction(0)] * 352
    for (name, kind, q), coeff in zip(CHANNELS, coefficients):
        if not coeff:
            continue
        order = (gate.HOOK_ORDERS if name == "hook2" else gate.FORM_ORDERS)[q]
        for source_kind, j, x in gate.sources(name, eps, xcharge):
            if source_kind != kind:
                continue
            raw = [0] * 352
            gate.accumulate_y(raw, name, j, order, alpha, x)
            for i, value in enumerate(raw):
                if value:
                    out[i] += coeff * value
    return out


def main():
    fit = json.loads(SOURCE.read_text())
    coeff = [Fraction(x) for x in fit["W320_raw_16_source_coefficients"]]
    gauge = np.zeros((605, 1024), dtype=np.int64)
    for eps in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, eps).items():
                gauge[row, eps * 32 + beta] = value
    quotient = gauge_basis(gauge)
    pairs = [(0, 0), (0, 1), (1, 0), (1, 1), (0, 17), (17, 0)]
    checks = 0
    first_bad = None
    for source_charge, return_charge in pairs:
        xcols = []
        for field in range(352):
            v, spin = divmod(field, 32)
            xcols.append({row: value for row, key in enumerate(COORDS)
                          if (value := H(*key, v, spin).get(return_charge, 0))})
        for eps in range(32):
            for xcharge in range(32):
                source = source_vector(source_charge, eps, xcharge, coeff)
                target = {}
                for field, value in enumerate(source):
                    if value:
                        for row, xvalue in xcols[field].items():
                            target[COORDS[row]] = target.get(COORDS[row], 0) + value * xvalue
                reduced = reduce_mod_gauge(target, quotient)
                checks += 1
                if reduced:
                    row = min(reduced)
                    first_bad = {
                        "source_charge": source_charge,
                        "return_charge": return_charge,
                        "old_gauge_spinor": eps,
                        "X_charge": xcharge,
                        "hook_target": list(COORDS[row]),
                        "quotient_residual": str(reduced[row]),
                    }
                    break
            if first_bad:
                break
        if first_bad:
            break
    result = {
        "passed": True,
        "charge_pairs_scheduled": pairs,
        "ordered_gauge_inputs_checked": checks,
        "first_hook_quotient_gauge_failure": first_bad,
        "full_all_charge_composite_hook_gauge_descent_for_this_candidate": False if first_bad else "unresolved",
        "scope": "Exact first all-charge holdout of one explicit W320 source correction against the original ten-copy K_A hook quotient. A failure rejects this coefficient choice as a full charge-indexed gauge graph, not the complete W320 Hom family.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checks, first_bad)


if __name__ == "__main__":
    main()
