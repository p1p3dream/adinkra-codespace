#!/usr/bin/env python3
"""Exact form11-X0 A-A holdout on the hook-repaired 13-copy candidate."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_form_degree01_screen as form

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_old_affine_concrete.json"
KA = BASE / "new_fermion1408_old_affine_ka_rank.json"
OUT = BASE / "new_fermion1408_old_affine_form11_aa.json"


def aa_entry(coefficients, source_axis, target_axis):
    form.RANK = 1
    form.TRIPLES = [(i,) for i in range(11)]
    source = {}
    for u in range(11):
        for q, value in enumerate(coefficients):
            if not value:
                continue
            spin, sign = gate.y_word("form1", source_axis,
                                     gate.FORM_ORDERS[q], u)[0]
            source[u, spin] = source.get((u, spin), 0) + value * sign
    output = Fraction(0)
    for (u, spin), value in source.items():
        if not value:
            continue
        for j, beta, sign in form.source_coefficients(gate.C, gate.G,
                                                       0, u, spin):
            if j == target_axis and beta == 0:
                output += value * sign
    return output


def main():
    fit = json.loads(SOURCE.read_text())
    ka = json.loads(KA.read_text())
    assert ka["exact_joint_auxiliary_gauge_rank_at_e0"] == 562
    coeff = [Fraction(x) for x in fit["per_irrep"]["form1"][0]]
    diagonal = [aa_entry(coeff, i, i) for i in range(1, 11)]
    assert diagonal == [Fraction(6517, 972)] * 10
    offdiag = aa_entry(coeff, 1, 2)
    assert offdiag == 0
    # The form11-X0 gauge source has support only at axis 0 because Kpsi(e0)
    # has vector slot 0. Thus any spatial target coordinate is ungauged.
    form.RANK = 1
    form.TRIPLES = [(i,) for i in range(11)]
    gauge_spatial = 0
    for eps in range(32):
        for j, _, _ in form.source_coefficients(gate.C, gate.G, 0, 0, eps):
            gauge_spatial += j != 0
    assert gauge_spatial == 0
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "source_copy": "form11-X0", "target_copy": "form11-X0",
        "all_ten_spatial_diagonal_old_XY_values": [str(x) for x in diagonal],
        "spatial_offdiagonal_1_to_2": str(offdiag),
        "all_32_gauge_source_form11_X0_spatial_entries_zero": True,
        "W1408_M_return_to_form11_X0": "0 by target-irrep support",
        "translation_coefficient_fixed_by_hook_block": "1",
        "exact_ungauged_spatial_residual": str(diagonal[0] - 1),
        "full_AA_closure_for_this_concrete_fit": False,
        "scope": "One exact irreducible spatial form11-X0 quotient coordinate rejects full pair00 A-A closure of this specific 13-copy affine fit. It does not exclude another affine fit or more W return channels.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (SOURCE, KA)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(diagonal[0], result["exact_ungauged_spatial_residual"])


if __name__ == "__main__":
    main()
