#!/usr/bin/env python3
"""Bounded independent exact audit of the P04 old-affine hook fit."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_all11_gauge_separator_screen as extra
import p04_aux_mixed_gauge_linear_screen as six


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"


def load(name: str) -> dict:
    return json.loads((BASE / name).read_text())


def sha(name: str) -> str:
    return hashlib.sha256((BASE / name).read_bytes()).hexdigest()


def main() -> None:
    fit = load("new_fermion1408_old_affine_concrete.json")
    full = load("new_fermion1408_old_affine_full_e0.json")
    hold = load("new_fermion1408_old_affine_holdout.json")
    aa = load("new_fermion1408_free_old_hook_aa.json")
    saved = load("all11_gauge_solution.json")
    assert all(x["passed"] for x in (fit, full, hold, aa))
    assert full["input_sha256"][str((BASE / "new_fermion1408_old_affine_concrete.json").relative_to(ROOT))] == sha("new_fermion1408_old_affine_concrete.json")
    assert hold["exact_unsym_gauge_rows_tested"] == 927 and hold["first_holdout_failure"] is None

    labels = ["gauge_left", "gauge_right"]
    for name, rel in six.FILES + [(name, rel) for name, _, rel in extra.FILES]:
        report = json.loads((ROOT / rel).read_text())
        labels.extend(f"{name}:{i}" for i in range(report["candidate_compositions"]))
    assert len(labels) == 114
    coeff = [Fraction(x) for x in fit["gauge_coefficients"]]
    for name, _ in six.FILES:
        coeff.extend(Fraction(x) for row in fit["per_irrep"][name] for x in row)
    for name, _, _ in extra.FILES:
        coeff.extend(Fraction(x) for row in fit["per_irrep"][name] for x in row)
    assert len(coeff) == 114
    assert [str(x) for x in fit["per_irrep"]["hook2"][0]] == ["-17/9720", "-1/540", "0", "0"]

    # Rebuild the 37 old-old coordinates directly from every stored irrep block.
    frozen = json.loads(six.FROZEN.read_text())
    rhs = [Fraction(int(x), 32) for g in frozen["groups"] for x in g["frozen_numerator_coordinates"]]
    assert len(rhs) == 37
    columns = [[Fraction(x) for g in frozen["groups"] for x in g[field]]
               for field in ("gauge_left_coordinates", "gauge_right_coordinates")]
    for name, rel in six.FILES + [(name, rel) for name, _, rel in extra.FILES]:
        report = json.loads((ROOT / rel).read_text())
        for i in range(report["candidate_compositions"]):
            columns.append([Fraction(x) for g in report["groups"] for x in g["candidate_coordinates"][i]])
    assert len(columns) == 114 and all(len(c) == 37 for c in columns)
    for i, target in enumerate(rhs):
        assert sum(coeff[j] * columns[j][i] for j in range(114)) == target

    # Independent ordering reconstruction for the nine selected gauge rows.
    selected = [i for i in saved["selected_independent_row_indices"] if i >= 37]
    assert len(selected) == 9
    for i in selected:
        alpha, beta, eps, u, spin = saved["first_534_unsym_descriptors"][i - 37]
        row = six.candidate_row(alpha, beta, eps, u, spin)
        for name, rank, _ in extra.FILES:
            row.extend(extra.form_values(rank, alpha, beta, eps, u, spin)
                       if name.startswith("form") else extra.hook_values(rank, alpha, beta, eps, u, spin))
        assert len(row) == 114
        assert sum(coeff[j] * Fraction(row[j]) for j in range(114)) == 0

    # All displayed pure-hook witnesses satisfy the exact affine identity.
    assert aa["pure_hook_source_columns_scanned"] == 605
    assert aa["quotient_rows_scanned"] == 8786
    assert aa["exact_relation_rank"] == 5
    for item in aa["witnesses"]:
        v = [Fraction(x) for x in item["old4_U_M_V_negative_identity"]]
        assert len(v) == 8
        assert -Fraction(17, 9720) * v[0] - Fraction(1, 540) * v[1] + v[5] / 3 + v[7] == 0

    active_copies = sum(any(Fraction(x) for x in row)
                        for rows in fit["per_irrep"].values() for row in rows)
    assert active_copies == 13
    denominator = fit["common_denominator"]
    assert all((x * denominator).denominator == 1 for x in coeff)
    sum_abs_numerators = sum(abs(int(x * denominator)) for x in coeff)
    assert sum_abs_numerators == 64989286497  # guard against coefficient drift
    assert full["checked_transverse_cells"] == 10485760 and full["all_transverse_zero"]
    assert full["longitudinal_max_abs_integer_numerator"] < 2**63

    receipt = {
        "schema": "p04-w1408-old-affine-independent-audit-v1",
        "passed": True,
        "input_sha256": {name: sha(name) for name in (
            "new_fermion1408_old_affine_concrete.json",
            "new_fermion1408_old_affine_full_e0.json",
            "new_fermion1408_old_affine_holdout.json",
            "new_fermion1408_free_old_hook_aa.json")},
        "active_auxiliary_copies": active_copies,
        "old_old_rows_verified_exactly": 37,
        "selected_gauge_rows_verified_exactly": 9,
        "independent_exact_gauge_holdouts": 927,
        "pure_hook_relation_witnesses_verified": len(aa["witnesses"]),
        "full_e0_transverse_cells_primary": full["checked_transverse_cells"],
        "full_e0_independently_recomputed": False,
        "scope": "Bounded exact audit of the concrete 13-copy P04 old-affine fit and selected hook relation. The primary full e0 gauge scan is hash-bound, not independently re-enumerated here. No full A-A closure, factorization, gauge graph, or off-shell claim.",
    }
    out = BASE / "new_fermion1408_old_affine_independent_audit.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(out, hashlib.sha256(out.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
