#!/usr/bin/env python3
"""Exact ungauged form55-X0 A-A holdout for the two-block 13-copy fit."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_form_degree01_screen as form

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_old_affine_two_block.json"
OUT = BASE / "new_fermion1408_old_affine_two_block_form55_holdout.json"


def entry(coeff, pair):
    form.RANK = 2
    form.TRIPLES = gate.INDEX["form2"]
    j = form.TRIPLES.index(pair)
    output = Fraction(0)
    for u in range(11):
        for q, value in enumerate(coeff):
            if not value:
                continue
            spin, sign = gate.y_word("form2", j, gate.FORM_ORDERS[q], u)[0]
            for target_j, beta, xsign in form.source_coefficients(
                    gate.C, gate.G, 0, u, spin):
                if target_j == j and beta == 0:
                    output += value * sign * xsign
    return output


def main():
    fit = json.loads(SOURCE.read_text())
    coeff = [Fraction(x) for x in fit["per_irrep"]["form2"][0]]
    diagonals = {f"{a},{b}": str(entry(coeff, (a, b)))
                 for a in range(1, 11) for b in range(a + 1, 11)}
    assert set(diagonals.values()) == {"-10283/648"}
    # X0 on Kpsi(e0) contracts the input vector index 0 into a two-form,
    # so its gauge projection has one index 0 and no spatial pair.
    form.RANK = 2
    form.TRIPLES = gate.INDEX["form2"]
    gauge_spatial = 0
    for eps in range(32):
        for j, _, _ in form.source_coefficients(gate.C, gate.G, 0, 0, eps):
            gauge_spatial += 0 not in form.TRIPLES[j]
    assert gauge_spatial == 0
    basis = []
    j = form.TRIPLES.index((1, 2))
    for q in range(6):
        one = [Fraction(int(k == q)) for k in range(6)]
        basis.append(entry(one, (1, 2)))
    assert basis == [2, -2, 2, -2, 2, 2]
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "source_and_target_copy": "form55-X0",
        "all_45_spatial_diagonal_entries": diagonals,
        "one_diagonal_value": "-10283/648",
        "translation_coefficient_from_hook_block": "1",
        "ungauged_residual": str(Fraction(-10283, 648) - 1),
        "six_return_order_diagonal_functional": [str(x) for x in basis],
        "all_32_form55_X0_gauge_sources_have_a_time_index": True,
        "W1408_M_return_to_form55_X0": "0 by target-irrep support",
        "full_AA_closure_for_this_two_block_fit": False,
        "scope": "Exact 45 spatial two-form quotient diagonal holdout rejects full pair00 A-A closure of this specific two-block 13-copy fit. Other affine fits, fermion reps and gauge presentations remain open.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result["one_diagonal_value"], result["ungauged_residual"])


if __name__ == "__main__":
    main()
