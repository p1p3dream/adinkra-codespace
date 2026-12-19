#!/usr/bin/env python3
"""Typed two-axis audit of the proposed STF54 to 275 gauge cancellation."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as old_y
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRIMARY = BASE / "hook_stf54_275_compensator.json"
OUT = BASE / "hook_stf54_275_compensator_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(a: dict, b: dict, coefficient: int = 1) -> dict:
    out = dict(a)
    for key, value in b.items():
        out[key] = out.get(key, 0) + coefficient * value
        if not out[key]:
            del out[key]
    return out


def symmetric_basis(t: int):
    spatial = list(range(2, 11))
    for i, j in itertools.combinations(spatial, 2):
        yield f"offdiag_{i}_{j}", [(i, j, 1), (j, i, 1)]
    for i in spatial[:-1]:
        yield f"diag_{i}_{spatial[-1]}", [(i, i, 1), (spatial[-1], spatial[-1], -1)]
    for j in spatial:
        yield f"boost_mixed_{j}", [(0, j, -t), (j, 0, -t), (1, j, 1), (j, 1, 1)]
    yield "boost_diag", [(0, 0, t * t), (0, 1, -t), (1, 0, -t),
                         (1, 1, 1), (2, 2, -(1 - t * t))]


@lru_cache(maxsize=None)
def y_action(hook_key, order_index: int, momentum_axis: int, vector: int):
    i, a, b = hook_key
    pair = (a, b)
    factors = {"A": gate.word(gate.G, pair), "i": gate.G[i],
               "p": gate.G[momentum_axis], "u": gate.G[vector]}
    action = gate.IDENTITY
    for item in gate.HOOK_ORDERS[order_index]:
        action = product(action, factors[item])
    metric = gate.ETA[vector] * gate.ETA[i]
    for j in pair:
        metric *= gate.ETA[j]
    return tuple((state, metric * sign) for state, sign in action)


def old_return(hook: dict, charge: int, momentum_coefficients: tuple[int, int]) -> np.ndarray:
    out = np.zeros(352, dtype=np.int64)
    for key, value in hook.items():
        for q in range(4):
            coefficient = int(old_y.OLD_COEFF[q] * 160) * value
            if not coefficient:
                continue
            for axis, momentum in enumerate(momentum_coefficients):
                if not momentum:
                    continue
                for u in range(11):
                    state, sign = y_action(key, q, axis, u)[charge]
                    out[32 * u + state] += momentum * coefficient * sign
    return out


def compensator_return(entries: list[tuple[int, int, int]], charge: int, factor: int) -> np.ndarray:
    out = np.zeros(352, dtype=np.int64)
    for u, b, coefficient in entries:
        state, sign = gate.G[b][charge]
        out[32 * u + state] += factor * coefficient * sign
    return out


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["relative_coefficient"] == 5040
    checked = 0
    mutation_hits = 0
    first_mutation = None
    sample = None
    digest = hashlib.sha256()
    tested_t = (-2, -1, 0, 1, 2)
    for t in tested_t:
        basis = list(symmetric_basis(t))
        assert len(basis) == 54
        for name, entries in basis:
            assert sum(gate.ETA[i] * coefficient for i, j, coefficient in entries if i == j) == 0
            for b in range(11):
                assert sum(coefficient * ((i == 0) + t * (i == 1))
                           for i, j, coefficient in entries if j == b) == 0
            hook0 = {}
            hook1 = {}
            for i, j, coefficient in entries:
                # The projected hook basis has a primal first slot. Raise the
                # covariant STF parameter's first slot before insertion.
                hook0 = add(hook0, projected_hook_basis(i, 0, j), coefficient * gate.ETA[i])
                hook1 = add(hook1, projected_hook_basis(i, 1, j), coefficient * gate.ETA[i])
            # The e0-normalized covariant hook source uses -p_cov=(1,-t).
            hook = add(hook0, hook1, -t)
            for charge in range(32):
                old = old_return(hook, charge, (1, t))
                new = compensator_return([(i, j, coefficient * gate.ETA[i] * gate.ETA[j])
                                          for i, j, coefficient in entries], charge, 1 - t * t)
                residual = old + 5040 * new
                assert not np.any(residual), (name, t, charge, np.flatnonzero(residual)[:8])
                digest.update(old.astype("<i8").tobytes())
                checked += 352
                if name == "offdiag_2_3" and charge == 0:
                    wrong_hook = add(hook0, hook1, t)
                    wrong = old_return(wrong_hook, charge, (1, t)) + 5040 * new
                    hit = int(np.count_nonzero(wrong))
                    mutation_hits += hit
                    if t == 1:
                        assert hit == 2
                        first_mutation = {"t": t, "wrong_covariant_sign_nonzero_cells": hit}
                    if t == 0:
                        sample = {"old_support": [[int(i), int(old[i])] for i in np.flatnonzero(old)],
                                  "new_support": [[int(i), int(new[i])] for i in np.flatnonzero(new)]}
    assert checked == 54 * len(tested_t) * 32 * 352
    assert mutation_hits and first_mutation
    result = {
        "schema": "p04-hook-stf54-275-compensator-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "common_transverse_STF9_basis_dimension": 44,
        "tested_full_transverse_STF_basis_dimension_per_momentum": 54,
        "momenta_covariant_contravariant": {"source_minus_p_cov": ["1", "-t"],
                                                "frozen_Y_p_contra": ["1", "t"]},
        "tested_t": list(tested_t),
        "checked_old_fermion_cells": checked,
        "all_cancellations_exact": True,
        "old_return_digest_sha256": digest.hexdigest(),
        "wrong_variance_mutation": first_mutation,
        "e0_first_source_control": sample,
        "scope": "Independent direct-gamma old-Y assembly for complete 54-dimensional transverse STF parameter bases along p=e0+t e1, all 32 charges and t=-2,-1,0,1,2. The residual has polynomial degree at most four in t for every displayed parameter family, so five distinct exact zeros certify the identity along this entire boost plane. It raises the covariant STF first index into the hook source, uses -p_cov=(1,-t) versus frozen-Y p_contra=(1,t), and lowers both compensator-return indices. The complete e0 BF quotient check is in the primary receipt. This does not certify arbitrary momentum, all 275 components or a global action/Q complex.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, first_mutation)


if __name__ == "__main__":
    main()
