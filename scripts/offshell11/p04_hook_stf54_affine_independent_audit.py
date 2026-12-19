#!/usr/bin/env python3
"""Independent exact dual-certificate replay for the STF54 affine screen."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_gauge_linear_screen as six
import p04_aux_all11_gauge_separator_screen as extra
import p04_hook_gauge_extension_rank as stf
import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as old_y

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRIMARY = BASE / "hook_stf54_old_y_affine_separator.json"
OUT = BASE / "hook_stf54_old_y_affine_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix: list[list[Fraction]]) -> int:
    """Fraction elimination without the producer's RREF routine."""
    a = [row[:] for row in matrix]
    if not a:
        return 0
    nrow, ncol = len(a), len(a[0])
    pivot = 0
    for col in range(ncol):
        found = next((i for i in range(pivot, nrow) if a[i][col]), None)
        if found is None:
            continue
        a[pivot], a[found] = a[found], a[pivot]
        factor = a[pivot][col]
        a[pivot][col:] = [x / factor for x in a[pivot][col:]]
        for i in range(pivot + 1, nrow):
            factor = a[i][col]
            if factor:
                a[i][col:] = [x - factor * y for x, y in zip(a[i][col:], a[pivot][col:])]
        pivot += 1
        if pivot == nrow:
            break
    return pivot


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["candidate_columns"] == 82
    frozen = json.loads(six.FROZEN.read_text())
    rhs = [Fraction(int(x), 32) for group in frozen["groups"]
           for x in group["frozen_numerator_coordinates"]]
    columns = [[Fraction(x) for group in frozen["groups"] for x in group[key]]
               for key in ("gauge_left_coordinates", "gauge_right_coordinates")]
    inputs = [six.FROZEN]
    for _, relative in six.FILES + [("form0", extra.FILES[0][2])]:
        path = ROOT / relative
        inputs.append(path)
        data = json.loads(path.read_text())
        for q in range(data["candidate_compositions"]):
            columns.append([Fraction(x) for group in data["groups"]
                            for x in group["candidate_coordinates"][q]])
    assert len(columns) == 82 and all(len(c) == 37 for c in columns)
    rows = [[col[i] for col in columns] for i in range(37)]
    descriptors = primary["additional_old_gauge_rows"]
    assert len(descriptors) == 2
    for alpha, beta, epsilon, vector, spinor in descriptors:
        row = six.candidate_row(alpha, beta, epsilon, vector, spinor)
        row += extra.form_values(0, alpha, beta, epsilon, vector, spinor)
        rows.append([Fraction(x) for x in row])
        rhs.append(Fraction(0))
    assert len(rows) == 39 and all(len(row) == 82 for row in rows)
    weights = [Fraction(0)] * 39
    for i, z in primary["dual_separator_nonzero_weights"]:
        weights[i] = Fraction(z)
    functional = [Fraction(0)] * 82
    functional[63] = functional[64] = Fraction(1)
    functional[65] = Fraction(-1)
    replay = [sum(w * rows[i][j] for i, w in enumerate(weights))
              for j in range(82)]
    assert replay == functional
    forced = sum(w * rhs[i] for i, w in enumerate(weights))
    assert forced == Fraction(21, 40)
    homogeneous_rank = rank(rows)
    augmented_rank = rank([row + [b] for row, b in zip(rows, rhs)])
    forbidden_rank = rank([row + [b] for row, b in zip(rows, rhs)]
                          + [functional + [Fraction(0)]])
    assert (homogeneous_rank, augmented_rank, forbidden_rank) == (39, 39, 40)
    assert sum(weights) != 0
    assert 60 * forced == Fraction(63, 2)
    layout = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["QGAUGEP1"]
    bf = np.memmap(ROOT / layout["path"], dtype="<i4", mode="r",
                   offset=layout["arrays"][0]["offset"], shape=(32, 231, 352))
    first_gauge = next(stf.new54_columns())
    old_fermion_numerator = np.zeros(352, dtype=np.int64)
    for key, value in first_gauge.items():
        j = stf.INDEX[key]
        for q, order in enumerate(gate.HOOK_ORDERS):
            coefficient = int(old_y.OLD_COEFF[q] * 160)
            if not coefficient:
                continue
            for u in range(11):
                output_spinor, gamma_sign = gate.y_word("hook2", j, order, u)[0]
                old_fermion_numerator[32 * u + output_spinor] += coefficient * value * gamma_sign
    assert [(int(i), int(old_fermion_numerator[i])) for i in np.flatnonzero(old_fermion_numerator)] == [(46, -5040), (81, -5040)]
    bf_cell_numerator = int(bf[0, 29].astype(np.int64) @ old_fermion_numerator)
    assert bf_cell_numerator == 5040 and Fraction(bf_cell_numerator, 160) == 60 * forced
    receipt = {
        "schema": "p04-hook-stf54-affine-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in inputs},
        "candidate_columns": 82,
        "rows": 39,
        "nonzero_dual_weights": sum(bool(w) for w in weights),
        "dual_annihilation_complete": replay == functional,
        "rank_homogeneous": homogeneous_rank,
        "rank_with_frozen": augmented_rank,
        "rank_with_forbidden_zero_stf54_row": forbidden_rank,
        "forced_hook2_combination": str(forced),
        "predicted_BF_metric_h_2_10": str(60 * forced),
        "direct_BF_metric_h_2_10_numerator_denominator": [bf_cell_numerator, 160],
        "direct_Y_seed_support": [[int(i), int(old_fermion_numerator[i])] for i in np.flatnonzero(old_fermion_numerator)],
        "legacy_BF_sha256": sha(ROOT / layout["path"]),
        "scope": "Independent Fraction elimination and dual certificate from the sealed 37 old-old receipt coordinates and two recomputed selected gauge rows, plus direct legacy BF on the proposed STF54 generator. The selected gauge row formulas share the producer's source tensors, so this is an independent linear replay, not a separately assembled covariance audit. It excludes the isolated STF54 extension only in the stated ten-copy support with frozen BF and unchanged old boson gauge; correlated gauge graphs and extra irreps remain open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), homogeneous_rank, forced)


if __name__ == "__main__":
    main()
