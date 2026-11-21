#!/usr/bin/env python3
"""Rank of frozen auxiliary Q on the proposed STF54 hook gauge fiber."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as aa
from p04_hook_gauge_extension_rank import INDEX, new54_columns
from p04_aux65_composition_screen import gamma_data

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/hook_stf54_q_gauge_rank.json"


def rank_p(matrix, p):
    a = matrix.copy() % p
    rank = 0
    pivot_columns = []
    for c in range(a.shape[1]):
        nz = np.flatnonzero(a[rank:, c])
        if not len(nz):
            continue
        i = rank + int(nz[0])
        if i != rank:
            a[[rank, i]] = a[[i, rank]]
        inv = pow(int(a[rank, c]), -1, p)
        a[rank, c:] = a[rank, c:] * inv % p
        active = np.flatnonzero(a[rank + 1:, c]) + rank + 1
        if len(active):
            a[active, c:] = (a[active, c:] - a[active, c, None] * a[rank, c:]) % p
        pivot_columns.append(c)
        rank += 1
        if rank == a.shape[0]:
            break
    return rank, pivot_columns


def main():
    gauges = list(new54_columns())
    assert len(gauges) == 54
    mat = np.zeros((320, 54 * 32), dtype=np.int64)
    for h, column in enumerate(gauges):
        for alpha in range(32):
            out = mat[:, 32 * h + alpha]
            for key, value in column.items():
                j = INDEX[key]
                for q, order in enumerate(gate.HOOK_ORDERS):
                    c = int(aa.OLD_COEFF[q] * 160)
                    if not c:
                        continue
                    for u in range(1, 11):
                        spin, sign = gate.y_word("hook2", j, order, u)[alpha]
                        out[32 * (u - 1) + spin] += c * value * sign
    assert np.max(np.abs(mat)) < (1 << 32)
    gamma, _ = gamma_data()
    trace = np.zeros((32, mat.shape[1]), dtype=np.int64)
    for u in range(1, 11):
        for s in range(32):
            t, sign = gamma[u][s]
            trace[t] += sign * mat[32 * (u - 1) + s]
    assert not np.any(trace)
    ranks = {}
    for p in (65521, 65519):
        r, pivots = rank_p(mat, p)
        ranks[str(p)] = {"rank": r, "pivot_columns_sha256": hashlib.sha256(
            np.asarray(pivots, dtype="<u2").tobytes()).hexdigest()}
    # A nonzero old-boson quotient cell on one proposed gauge generator is a
    # direct Q-stability failure under the frozen old BF and old boson gauge.
    layout = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())[
        "formats"]["QGAUGEP1"]
    bf = np.memmap(ROOT / layout["path"], dtype="<i4", mode="r",
                   offset=layout["arrays"][0]["offset"], shape=(32, 231, 352))
    seed = np.zeros(352, dtype=np.int64)
    seed[32:] = mat[:, 0]
    for key, value in gauges[0].items():
        j = INDEX[key]
        for q, order in enumerate(gate.HOOK_ORDERS):
            c = int(aa.OLD_COEFF[q] * 160)
            spin, sign = gate.y_word("hook2", j, order, 0)[0]
            seed[spin] += c * value * sign
    metric_pairs = list(itertools.combinations_with_replacement(range(11), 2))
    metric_index = metric_pairs.index((2, 10))
    boson = bf[0].astype(np.int64) @ seed
    assert metric_index == 29 and boson[metric_index] == 5040
    assert all(0 not in metric_pairs[i] for i in [metric_index])
    result = {
        "passed": all(x["rank"] == 288 for x in ranks.values()),
        "input_stf54_dimension": 54,
        "charge_dimension": 32,
        "old_gravitino_quotient_dimension": 320,
        "output_rank_over_Q": 288 if all(x["rank"] == 288 for x in ranks.values()) else None,
        "exact_rank_upper_bound": "All 32 gamma-trace rows vanish on all 1728 columns; spatial gamma trace has rank32, so image dimension at most 320-32=288.",
        "gamma_trace_zero_cells": int(trace.size),
        "modular_rank_checks": ranks,
        "matrix_nonzero_cells": int(np.count_nonzero(mat)),
        "max_abs_numerator": int(np.max(np.abs(mat))),
        "coefficient_denominator": 160,
        "matrix_sha256": hashlib.sha256(mat.astype("<i8").tobytes()).hexdigest(),
        "single_cell_mutation_detected": hashlib.sha256(
            (mat + np.eye(320, 1728, dtype=np.int64)).astype("<i8").tobytes()).hexdigest()
            != hashlib.sha256(mat.astype("<i8").tobytes()).hexdigest(),
        "old_boson_return_witness": {"old_BF_charge": 0,
            "new_gauge_parameter_index": 0, "Y_charge": 0,
            "metric_pair": [2, 10], "boson_index": metric_index,
            "numerator": int(boson[metric_index]), "denominator": 160,
            "old_boson_gauge_value": 0,
            "meaning": "Pure spatial metric coordinate is outside unchanged old B gauge at e0."},
        "legacy_BF_sha256": layout["sha256"],
        "scope": "Frozen Y on proposed STF54 hook gauge at p=e0. Its image modulo Kpsi is exactly the 288-dimensional spatial gamma-traceless vector-spinor kernel. Frozen BF sends one such gauge descendant to non-gauge spatial metric h_(2,10), so the direct extension with unchanged old fermion/boson gauge and laws is not Q-stable. New gauge graphs, compensators or changed Y remain open.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    assert result["passed"], result
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result)


if __name__ == "__main__":
    main()
