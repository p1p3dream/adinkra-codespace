#!/usr/bin/env python3
"""Vectorized exhaustive e0 gauge test of the concrete all11 P04 affine fit."""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import struct
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_aux_hook_projector import hook
import p04_aux_form_degree01_screen as form

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_old_affine_two_block.json"
OUT = BASE / "new_fermion1408_old_affine_two_block_full_e0.json"
ALPHA = np.arange(32)
EXTRA = ("form0", "form4", "form5", "hook4", "hook5")


@lru_cache(maxsize=None)
def extra_index(name):
    if name.startswith("form"):
        return tuple(itertools.combinations(range(11), int(name[4:])))
    k = int(name[4:])
    return tuple((i, axes) for i in range(11)
                 for axes in itertools.combinations(range(11), k))


@lru_cache(maxsize=None)
def y_actions(name, j, q, u):
    if name not in EXTRA:
        order = (gate.FORM_ORDERS if name.startswith("form")
                 else gate.H1_ORDERS if name == "hook1"
                 else gate.HOOK_ORDERS)[q]
        first = gate.y_word(name, j, order, u)
        actions = [first]
        if name == "hook1":
            a, b = gate.INDEX[name][j]
            if a != b:
                factors = {"a": gate.G[b], "b": gate.G[a],
                           "p": gate.G[0], "u": gate.G[u]}
                act = gate.IDENTITY
                for symbol in order:
                    act = product(act, factors[symbol])
                actions.append(tuple((target, sign * gate.ETA[u] * gate.ETA[a] * gate.ETA[b])
                                     for target, sign in act))
    elif name.startswith("form"):
        axes = extra_index(name)[j]
        factors = {"A": word(gate.G, axes), "p": gate.G[0], "u": gate.G[u]}
        metric = gate.ETA[u]
        for axis in axes:
            metric *= gate.ETA[axis]
        act = gate.IDENTITY
        for symbol in gate.FORM_ORDERS[q]:
            act = product(act, factors[symbol])
        actions = [tuple((target, metric * sign) for target, sign in act)]
    else:
        i, axes = extra_index(name)[j]
        factors = {"A": word(gate.G, axes), "i": gate.G[i],
                   "p": gate.G[0], "u": gate.G[u]}
        metric = gate.ETA[u] * gate.ETA[i]
        for axis in axes:
            metric *= gate.ETA[axis]
        act = gate.IDENTITY
        for symbol in gate.HOOK_ORDERS[q]:
            act = product(act, factors[symbol])
        actions = [tuple((target, metric * sign) for target, sign in act)]
    return tuple((np.array([x[0] for x in action], dtype=np.int64),
                  np.array([x[1] for x in action], dtype=np.int64))
                 for action in actions)


def extra_sources_for_epsilon(eps):
    result = {name: defaultdict(list) for name in EXTRA}
    for name in EXTRA:
        if name.startswith("form"):
            rank = int(name[4:])
            form.RANK = rank
            form.TRIPLES = list(extra_index(name))
            for kind in (0, 1):
                for j, beta, value in form.source_coefficients(gate.C, gate.G,
                                                                kind, 0, eps):
                    result[name][beta].append((kind, j, int(value)))
        else:
            rank = int(name[4:])
            for j, (i, axes) in enumerate(extra_index(name)):
                for beta, value in hook(rank, i, axes, 0, eps).items():
                    result[name][beta].append((0, j, int(value)))
    return result


def evaluate(eps, beta, coefficients, extra_sources):
    out = np.zeros((32, 11, 32), dtype=np.int64)
    for name, matrix in coefficients.items():
        if not any(any(row) for row in matrix):
            continue
        sources = (extra_sources[name].get(beta, ()) if name in EXTRA
                   else gate.sources(name, eps, beta))
        for kind, j, x in sources:
            for q, coeff in enumerate(matrix[kind]):
                if not coeff:
                    continue
                scale = int(coeff * x)
                for u in range(11):
                    for targets, signs in y_actions(name, j, q, u):
                        out[ALPHA, u, targets] += scale * signs
    return out


def main():
    data = json.loads(SOURCE.read_text())
    denominator = data["common_denominator"]
    coefficients = {name: [[int(Fraction(x) * denominator) for x in row]
                           for row in matrix]
                    for name, matrix in data["per_irrep"].items()}
    # The six older branches must agree with the independently sealed scalar
    # evaluator before any expanded full-e0 inference.
    old_coeff = {name: gate.COEFF[name] for name in gate.COEFF}
    old_extra = {name: [] for name in EXTRA}
    old_extra = {name: {} for name in EXTRA}
    canaries = 0
    for eps, beta in ((0, 0), (17, 2), (25, 22)):
        actual = evaluate(eps, beta, old_coeff, old_extra)
        for alpha in (0, 7, 31):
            assert actual[alpha].reshape(352).tolist() == gate.vector(alpha, beta, eps)
            canaries += 1
    max_eps = int(os.environ.get("P04_MAX_EPS", "32"))
    assert 1 <= max_eps <= 32
    digest = hashlib.sha256()
    max_abs = 0
    longitudinal_nz = 0
    first_bad = None
    for eps in range(max_eps):
        extra_sources = extra_sources_for_epsilon(eps)
        for beta in range(32):
            output = evaluate(eps, beta, coefficients, extra_sources)
            transverse = output[:, 1:, :]
            if np.any(transverse):
                alpha, index, spin = np.argwhere(transverse)[0]
                first_bad = {
                    "new_charge": int(alpha), "X_charge": beta,
                    "old_gauge_spinor": eps, "output_vector": int(index) + 1,
                    "output_spinor": int(spin),
                    "integer_numerator": int(transverse[alpha, index, spin]),
                }
                break
            longitudinal = output[:, 0, :]
            longitudinal_nz += int(np.count_nonzero(longitudinal))
            max_abs = max(max_abs, int(np.max(np.abs(longitudinal))))
            digest.update(longitudinal.astype("<i8").tobytes())
        print("epsilon", eps, "first_bad", first_bad, flush=True)
        if first_bad:
            break
    result = {
        "passed": first_bad is None and max_eps == 32,
        "max_old_gauge_spinors": max_eps,
        "completed_old_gauge_spinors": eps + 1,
        "six_irrep_old_evaluator_exact_canaries": canaries,
        "first_transverse_failure": first_bad,
        "all_transverse_zero": first_bad is None,
        "checked_transverse_cells": (eps * 32 + (beta + 1)) * 32 * 10 * 32
        if first_bad else max_eps * 32 * 32 * 10 * 32,
        "longitudinal_nonzero_cells": longitudinal_nz,
        "longitudinal_max_abs_integer_numerator": max_abs,
        "longitudinal_digest": digest.hexdigest(),
        "common_denominator": denominator,
        "scope": "Exact vectorized all11-irrep e0 unsym gauge cycle for the concrete affine fit, with exact old-six evaluator canaries. Only full max_eps32 and zero transverse residual supports full reference gauge descent. This does not prove A-A closure or off-shell completion.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result["passed"], first_bad, result["checked_transverse_cells"])


if __name__ == "__main__":
    main()
