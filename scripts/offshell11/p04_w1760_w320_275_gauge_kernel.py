#!/usr/bin/env python3
"""Exact W1760 plus W320 gauge kernel on the constrained 275 graph."""
from __future__ import annotations

import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_aux65_composition_screen import ETA
from p04_hook_gauge_extension_rank import insert, new54_columns, old_columns
from p04_new_fermion1408_gamma2_aa_span import reduce_mod_gauge
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_w1760_275_low_slice import G, gamma_trace, return_hook, source275, tensor275

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "w1760_w320_275_gauge_kernel.json"


def gauge_basis():
    basis = {}
    for col in old_columns():
        insert(basis, col)
    assert len(basis) == 55
    for col in new54_columns():
        insert(basis, col)
    assert len(basis) == 109
    return basis


def source320(T, alpha):
    out = np.zeros(352, dtype=np.int64)
    for u in range(11):
        for b in range(11):
            z = int(T[u, 0, b])  # p=e0, so p^a T_uab=T_u0b
            if z:
                spin, sign = G[b][alpha]
                out[32 * u + spin] += ETA[b] * z * sign
    # Symmetric tracefree T gives a gamma-traceless vector-spinor.
    trace = np.zeros(32, dtype=np.int64)
    for u in range(11):
        for spin in np.flatnonzero(out[32*u:32*(u+1)]):
            target, sign = G[u][int(spin)]
            trace[target] += ETA[u] * int(out[32*u+spin]) * sign
    assert not np.any(trace)
    return out


@lru_cache(maxsize=None)
def x_column(beta, v, spin):
    return {key: z for key in COORDS if (z := H(*key, v, spin).get(beta, 0))}


def return320(psi, beta):
    out = {}
    for field in np.flatnonzero(psi):
        v, spin = divmod(int(field), 32)
        for key, z in x_column(beta, v, spin).items():
            out[key] = out.get(key, 0) + int(psi[field]) * z
    return {key: z for key, z in out.items() if z}


def add_scaled(out, source, factor):
    for key, z in source.items():
        value = out.get(key, 0) + factor * z
        if value:
            out[key] = value
        else:
            out.pop(key, None)


def main():
    basis = gauge_basis()
    samples = []
    total_pairs = 0
    raw_terms = 0
    wrong_coefficient_detected = False
    for name, h in (("offdiagonal_h12", {(1, 2): 1}),
                    ("diagonal_h11_minus_h1010", {(1, 1): 1, (10, 10): -1})):
        T = tensor275({0: 1}, h)
        first_rows = []
        for alpha in range(32):
            chi0 = source275(T, {0: 1}, alpha, 0)
            chi1 = source275(T, {0: 1}, alpha, 1)
            psi = source320(T, alpha)
            for beta in range(32):
                pieces = [return_hook(chi0, beta), return_hook(chi1, beta),
                          return320(psi, beta)]
                combined = dict(pieces[0])
                add_scaled(combined, pieces[1], -1)
                add_scaled(combined, pieces[2], -3)
                raw_terms += len(combined)
                assert not reduce_mod_gauge(combined, basis), (name, alpha, beta)
                total_pairs += 1
                if alpha == 0 and beta in (0, 1) and name == "offdiagonal_h12":
                    target = 65 if beta == 0 else 66
                    first_rows.append([str(reduce_mod_gauge(piece, basis).get(target, 0))
                                       for piece in pieces])
                    mutant = dict(combined)
                    add_scaled(mutant, pieces[2], 1)  # change W320 -3 to -2
                    wrong_coefficient_detected |= bool(reduce_mod_gauge(mutant, basis))
        samples.append({"source": name, "charge_pairs": 1024,
                        "nonnull_two_row_values_U0_U1_W320": first_rows})
    assert total_pairs == 2048 and wrong_coefficient_detected
    assert samples[0]["nonnull_two_row_values_U0_U1_W320"] == [
        ["-800/3", "-560/3", "-80/3"], ["-90", "-180", "30"]]
    result = {
        "passed": True,
        "momentum": "e0",
        "gauge_hook_rank": len(basis),
        "source_channels": ["W1760 Pi(p.T)", "W1760 Pi(T slash(p) Gamma)",
                            "W320 p.T.Gamma"],
        "gauge_kernel_coefficients": [1, -1, -3],
        "tested_charge_pairs": total_pairs,
        "raw_combined_return_terms": raw_terms,
        "samples": samples,
        "W320_coefficient_minus_one_mutation_detected": wrong_coefficient_detected,
        "covariance_extension": "Both source basis tensors lie in the irreducible Spin10 STF54. All maps and the old-plus-new gauge quotient are stabilizer-equivariant, so complete 32x32 cancellation on one nonzero source implies cancellation on the entire STF54 module. The second independent source is an exact holdout.",
        "scope": "Gauge-valued hook return for this concrete W1760+W320 coefficient combination at p=e0. It is not full fermion-gauge descent, A-A closure, a new irreducible sector, or a complete off-shell formulation.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(total_pairs, raw_terms, samples)


if __name__ == "__main__":
    main()
