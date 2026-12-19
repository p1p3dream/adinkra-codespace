#!/usr/bin/env python3
"""Exact one-copy W1760 return-gauge minor and actual-null holdout."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_hook_gauge_extension_rank import insert, new54_columns, old_columns
from p04_hook_stf54_275_compensator import tracefree65_basis
from p04_hook_stf54_275_curve_covariance import source as graph_hook
from p04_new_fermion1408_gamma2_aa_span import reduce_mod_gauge
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_w1760_275_low_slice import return_hook, source275, tensor275
from verify_p04_first_slice_rank import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "w1760_275_gauge_minor.json"


def nonnull_basis():
    old = {}
    for column in old_columns():
        insert(old, column)
    out = {k: dict(v) for k, v in old.items()}
    for column in new54_columns():
        insert(out, column)
    assert len(old) == 55 and len(out) == 109
    return out


def null_basis(sign):
    p = np.array([1, 1] + [0] * 9, dtype=np.int64)
    old = {}
    for eps in range(32):
        for beta in range(32):
            column = {key: H(*key, 0, eps).get(beta, 0)
                      + sign * H(*key, 1, eps).get(beta, 0)
                      for key in COORDS}
            insert(old, column)
    basis = tracefree65_basis()
    contraction = np.asarray([p @ h for h in basis], dtype=np.int64).T
    reduced, pivots = rref(contraction.tolist(), 65)
    free = [j for j in range(65) if j not in pivots]
    assert len(old) == 55 and len(free) == 54
    out = {k: dict(v) for k, v in old.items()}
    for j in free:
        h = basis[j].copy()
        for row, pivot in enumerate(pivots):
            h -= int(reduced[row][j]) * basis[pivot]
        parameter = {(a, b): int(h[a, b]) for a in range(11) for b in range(a, 11)
                     if h[a, b]}
        insert(out, graph_hook({0: 1, 1: 1}, parameter))
    return len(old), len(out), out


def main():
    basis = nonnull_basis()
    T = tensor275({0: 1}, {(1, 2): 1})
    samples = []
    for alpha, beta, target in ((0, 0, 65), (0, 1, 66)):
        values = []
        for kind in (0, 1):
            chi = source275(T, {0: 1}, alpha, kind)
            projected = reduce_mod_gauge(return_hook(chi, beta), basis)
            values.append(projected.get(target, 0))
        samples.append([str(x) for x in values])
    from fractions import Fraction
    a, b = [Fraction(x) for x in samples[0]]
    c, d = [Fraction(x) for x in samples[1]]
    det = a * d - b * c
    assert samples == [["-800/3", "-560/3"], ["-90", "-180"]]
    assert det == 31200
    null_counts = {}
    pnull = {0: 1, 1: 1}
    hnull = {(0, 2): 1, (1, 2): -1}
    Tnull = tensor275(pnull, hnull)
    for sign in (1, -1):
        old_rank, gauge_rank, null = null_basis(sign)
        bad = 0
        raw_terms = 0
        for alpha in range(32):
            chi = source275(Tnull, pnull, alpha, 1)
            for beta in range(32):
                column = return_hook(chi, beta)
                raw_terms += len(column)
                if reduce_mod_gauge(column, null):
                    bad += 1
        assert bad == 0
        null_counts[str(sign)] = {"old_hook_gauge_rank": old_rank,
                                  "joint_hook_gauge_rank": gauge_rank,
                                  "tested_charge_pairs": 1024,
                                  "raw_return_terms": raw_terms,
                                  "nongauge_charge_pairs": bad}
    result = {
        "passed": True,
        "nonnull_e0_gauge_ranks": {"old": 55, "with_stf54": 109},
        "nonnull_two_source_gauge_rows": samples,
        "nonnull_exact_determinant": str(det),
        "nonnull_conclusion": "The two natural momentum-linear 275-to-W1760 source channels have independent non-gauge hook returns under the unique constant W1760-to-hook map. For one W1760 copy, gauge descent with a nonzero hook-return coefficient forces both source coefficients zero on this 275 graph.",
        "actual_null_branch_checks": null_counts,
        "supersedes": "Null quotient counts in w1760_275_low_slice.json used the e0 gauge basis and are not valid; actual-null membership is zero for both old Kpsi sign branches.",
        "mutation_control": {"second_row_first_value_plus_one_changes_determinant":
                             a * d - b * (c + 1) != det},
        "scope": "Bounded one-copy W1760 graph compatibility with complete two-dimensional momentum-linear A275 source Hom and unique constant hook return, conditional on typed source/return maps. Extra fermion copies, other A sources, changed old laws and full Q closure remain open.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(samples, det, null_counts)


if __name__ == "__main__":
    main()
