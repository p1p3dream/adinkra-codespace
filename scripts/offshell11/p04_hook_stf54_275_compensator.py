#!/usr/bin/env python3
"""Exact e0 constrained-gauge graph cancellation with a 275 compensator."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as aa
from p04_aux65_composition_screen import gamma_data
from p04_hook_gauge_extension_rank import INDEX, new54_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "hook_stf54_275_compensator.json"


def rank_p(matrix, p):
    a = matrix.copy() % p
    rank = 0
    for c in range(a.shape[1]):
        nonzero = np.flatnonzero(a[rank:, c])
        if not len(nonzero):
            continue
        pivot = rank + int(nonzero[0])
        if pivot != rank:
            a[[rank, pivot]] = a[[pivot, rank]]
        a[rank, c:] = a[rank, c:] * pow(int(a[rank, c]), -1, p) % p
        below = np.flatnonzero(a[rank + 1:, c]) + rank + 1
        if len(below):
            a[below, c:] = (a[below, c:] - a[below, c, None] * a[rank, c:]) % p
        rank += 1
        if rank == a.shape[0]:
            break
    return rank


def tracefree65_basis():
    out = []
    for i in range(1, 11):
        h = np.zeros((11, 11), dtype=np.int64)
        h[0, 0] = h[i, i] = 1
        out.append(h)
    for i, j in itertools.combinations(range(11), 2):
        h = np.zeros((11, 11), dtype=np.int64)
        h[i, j] = h[j, i] = 1
        out.append(h)
    assert len(out) == 65
    return out


def main():
    gamma, _ = gamma_data()
    gauges = list(new54_columns())
    pairs = list(itertools.combinations(range(1, 11), 2))
    assert len(gauges) == 54 and len(pairs) == 45
    layout = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())[
        "formats"]["QGAUGEP1"]
    bf = np.memmap(ROOT / layout["path"], dtype="<i4", mode="r",
                   offset=layout["arrays"][0]["offset"], shape=(32, 231, 352))
    metric = list(itertools.combinations_with_replacement(range(11), 2))
    three = list(itertools.combinations(range(11), 3))
    physical = [i for i, pair in enumerate(metric) if 0 not in pair]
    physical += [66 + i for i, triple in enumerate(three) if 0 not in triple]
    assert len(physical) == 175
    old_fermion_zero_cells = 0
    old_boson_zero_cells = 0
    mutated_nonzero = None
    source_digest = hashlib.sha256()
    for hno, hook in enumerate(gauges):
        if hno < 45:
            i, j = pairs[hno]
            entries = [(i, j, 1), (j, i, 1)]
        else:
            i = hno - 44
            entries = [(i, i, 1), (10, 10, -1)]
        for alpha in range(32):
            old = np.zeros(352, dtype=np.int64)
            for key, value in hook.items():
                coord = INDEX[key]
                for q, order in enumerate(gate.HOOK_ORDERS):
                    c = int(aa.OLD_COEFF[q] * 160)
                    if c:
                        gate.accumulate_y(old, "hook2", coord, order, alpha, c * value)
            new = np.zeros(352, dtype=np.int64)
            for u, b, value in entries:
                spin, sign = gamma[b][alpha]
                new[32 * u + spin] += value * sign
            source_digest.update(old.astype("<i8").tobytes())
            source_digest.update(new.astype("<i8").tobytes())
            assert not np.any(old + 5040 * new)
            old_fermion_zero_cells += 352
            if hno == 0 and alpha == 0:
                assert old[46] == old[81] == -5040
                assert new[46] == new[81] == 1
                mutated_nonzero = int(np.count_nonzero(old + 5039 * new))
                assert mutated_nonzero == 2
            # Independent archived BF projection check on all 32 return
            # charges and all 175 nongauge old metric/three-form coordinates.
            old_output = np.zeros((32, 175), dtype=np.int64)
            new_output = np.zeros((32, 175), dtype=np.int64)
            for f in np.flatnonzero(old):
                old_output += int(old[f]) * bf[:, physical, int(f)].astype(np.int64)
            for f in np.flatnonzero(new):
                new_output += int(new[f]) * bf[:, physical, int(f)].astype(np.int64)
            assert not np.any(old_output + 5040 * new_output)
            old_boson_zero_cells += old_output.size
    assert old_fermion_zero_cells == 608256
    assert old_boson_zero_cells == 9676800
    basis = tracefree65_basis()
    constraint_ranks = {}
    for name, p in [("nonnull_e0", np.array([1] + [0] * 10, dtype=np.int64)),
                    ("null_e0_plus_e1", np.array([1, 1] + [0] * 9, dtype=np.int64))]:
        contraction = np.asarray([p @ h for h in basis], dtype=np.int64).T
        constraint_ranks[name] = {str(prime): rank_p(contraction, prime)
                                  for prime in (65521, 65519)}
        assert set(constraint_ranks[name].values()) == {11}
    result = {
        "passed": True,
        "new_bosonic_compensator": "Spin11 symmetric tracefree rank3, dimension275",
        "gauge_parameter_module": "ker[p contraction: Sym2_0(V) -> V], rank54 at both tested nonzero fibers",
        "gauge_parameter_contraction_ranks": constraint_ranks,
        "momentum": "e0", "hook_gauge_source": "P_hook(h_{i[a} p_{b]})",
        "compensator_gauge_source": "STF(p_(a h_bc)) with T_0ij=h_ij on transverse STF54",
        "new_return": "Y275_alpha(T)_u = T_uab p^a Gamma^b alpha, in the e0 transverse frame",
        "relative_coefficient": 5040,
        "old_fermion_zero_cells": old_fermion_zero_cells,
        "old_boson_quotient_zero_cells": old_boson_zero_cells,
        "matrix_input_sha256": source_digest.hexdigest(),
        "relative_coefficient_minus_one_mutation_nonzero_cells": mutated_nonzero,
        "legacy_BF_sha256": layout["sha256"],
        "scope": "Exact all54 by all32 old-fermion cancellation at e0, plus all32 BF-return charges on 175 old nongauge boson coordinates. Global Spin11 covariance, null-fiber polynomial identity, remaining full65 parameter directions, compensator X/action, and full Q closure are not certified here.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: result[k] for k in ("old_fermion_zero_cells", "old_boson_quotient_zero_cells", "gauge_parameter_contraction_ranks")})


if __name__ == "__main__":
    main()
