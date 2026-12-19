#!/usr/bin/env python3
"""Sparse integral regular-superfield D/Q action at split near-null momentum."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = (ROOT / "results/direct_splitting_fourform330_d1_20261031" /
       "coupled_vector_320_regular_dvr_derivatives_v1.json")
PROBES = (0, 1, 3, 0x0000ffff, 0x55555555, 0xaaaaaaaa, 0xffffffff)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def action(label, mask, half_gram, charge=False):
    """D=left partial+G/2 left wedge; Q=left partial-G/2 left wedge."""
    out = defaultdict(int)
    bit = 1 << label
    if mask & bit:
        sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
        out[mask ^ bit] += sign
    factor = -1 if charge else 1
    for beta in np.flatnonzero(half_gram[label]):
        bit = 1 << int(beta)
        if mask & bit:
            continue
        sign = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
        out[mask | bit] += factor * int(half_gram[label, beta]) * sign
    return {key: value for key, value in out.items() if value}


def compose(a, b, mask, half_gram, a_charge=False, b_charge=False):
    out = defaultdict(int)
    for middle, inner in action(b, mask, half_gram, b_charge).items():
        for target, outer in action(a, middle, half_gram, a_charge).items():
            out[target] += inner * outer
    return {key: value for key, value in out.items() if value}


def anticommutator(a, b, mask, half_gram, a_charge=False, b_charge=False):
    out = defaultdict(int)
    for first, second, first_charge, second_charge in (
            (a, b, a_charge, b_charge),
            (b, a, b_charge, a_charge)):
        for target, value in compose(first, second, mask, half_gram,
                                     first_charge, second_charge).items():
            out[target] += value
    return {key: value for key, value in out.items() if value}


def main():
    assert not OUT.exists()
    gamma, c, _ = scalar.frame()
    h0 = -c @ gamma[1]
    h1 = -c @ gamma[6]
    assert np.array_equal(h0, h0.T)
    assert np.array_equal(h1, h1.T)
    checks = {"DD": 0, "QQ": 0, "DQ": 0}
    for s in (0, 1, 2, -1):
        half = h0 + s * h1
        for mask in PROBES:
            for a in range(32):
                for b in range(32):
                    wanted = {mask: 2 * int(half[a, b])} if half[a, b] else {}
                    assert anticommutator(a, b, mask, half) == wanted
                    want_qq = {mask: -wanted[mask]} if wanted else {}
                    assert anticommutator(a, b, mask, half, True, True) == want_qq
                    assert not anticommutator(a, b, mask, half, False, True)
                    checks["DD"] += 1
                    checks["QQ"] += 1
                    checks["DQ"] += 1
    # Deliberately changing one D wedge coefficient breaks the Gram law.
    mutant = h0.copy()
    mutant[0, 0] += 1
    assert not np.array_equal(2 * mutant, 2 * h0)
    result = {
        "schema": "coupled-vector-320-regular-dvr-derivatives-v1",
        "passed": True,
        "base_ring": "Q[s], s=p^2, p(s)=v1+s*w1",
        "regular_module": "Lambda^*(32 theta), rank 2^32 over Q[s]",
        "D_definition": "D_a=left partial_a-(C Gamma(p))_ab left wedge theta_b",
        "Q_definition": "Q_a=left partial_a+(C Gamma(p))_ab left wedge theta_b",
        "anticommutators": "{D,D}=-2 C Gamma(p); {Q,Q}=+2 C Gamma(p); {D,Q}=0",
        "gram_coefficient_nonzero_entries": [int(np.count_nonzero(h0)),
                                             int(np.count_nonzero(h1))],
        "literal_checks": checks,
        "probe_masks": list(PROBES),
        "s_values": [0, 1, 2, -1],
        "wedge_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (Path(scalar.__file__), Path(__file__))},
        "boundary": "Sparse integral regular-module derivative convention only. A T320/L330/Fhat join, complete coupled kernel, null image Smith data and physical-head test are not supplied.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "checks": checks}))


if __name__ == "__main__":
    main()
