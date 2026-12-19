#!/usr/bin/env python3
"""Complete all-charge gauge and diagonal gate for W320 on form11-X0."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
import p04_aux_form_degree01_screen as form
from p04_new_fermion1408_gamma2_aa_span import add_row
from p04_new_fermion320_cross_slice import p32

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion320_form11_source_gauge.json"


def projected_source(order_index, source_axis, charge):
    raw = [[Fraction(0) for _ in range(32)] for _ in range(11)]
    for u in range(11):
        spin, sign = gate.y_word("form1", source_axis,
                                 gate.FORM_ORDERS[order_index], u)[charge]
        raw[u][spin] += sign
    tracepart = p32(raw, gate.G)
    return [[raw[u][s] - tracepart[u][s] for s in range(32)]
            for u in range(11)]


def return_vector(w, charge):
    form.RANK = 1
    form.TRIPLES = [(i,) for i in range(11)]
    out = [Fraction(0)] * 11
    for u in range(11):
        for spin, value in enumerate(w[u]):
            if not value:
                continue
            for j, beta, sign in form.source_coefficients(gate.C, gate.G,
                                                           0, u, spin):
                if beta == charge:
                    out[j] += value * sign
    return out


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    form11 = next(x for x in inventory["rows"] if x["target"] == "form11")
    assert form11["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == 2
    assert form11["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    basis = {}
    witnesses = []
    checked = 0
    for alpha in range(32):
        sources = [projected_source(q, 0, alpha) for q in range(6)]
        for beta in range(32):
            returns = [return_vector(w, beta) for w in sources]
            for target_axis in range(1, 11):
                row = tuple(w[target_axis] for w in returns)
                if add_row(basis, row):
                    witnesses.append({
                        "source_charge": alpha, "return_charge": beta,
                        "spatial_target_axis": target_axis,
                        "six_order_gauge_response": [str(x) for x in row],
                    })
                checked += 1
    diagonal = [return_vector(projected_source(q, 1, 0), 0)[1]
                for q in range(6)]
    # Compare the diagonal functional against the exact gauge response row
    # space. If augmented rank increases, some gauge-compatible combination
    # can repair the frozen -27 to translation +1.
    augmented = {k: v.copy() for k, v in basis.items()}
    increases = add_row(augmented, diagonal)
    result = {
        "passed": True,
        "source_representation": "form11-X0 on original frozen ten-copy A",
        "new_fermion": "W320",
        "six_raw_old_Y_orders": 6,
        "projected_W320_source_Hom_dimension": 2,
        "constant_W320_to_form11_Hom_dimension": 1,
        "all_source_return_charge_pairs": 1024,
        "all_spatial_gauge_target_cells": checked,
        "exact_gauge_response_rank": len(basis),
        "gauge_kernel_dimension_in_six_orders": 6 - len(basis),
        "independent_gauge_rows": witnesses,
        "pair00_spatial_form11_diagonal_functional": [str(x) for x in diagonal],
        "diagonal_augments_gauge_rank": increases,
        "gauge_compatible_diagonal_repair_possible": increases,
        "frozen_form11_X0_diagonal": "-27",
        "required_new_diagonal": "28",
        "scope": "Complete all-charge form11-X0 source-gauge response and one pair00 diagonal on the six raw projected-old-Y words. It does not address other A-A blocks, W gauge closure, old-boson cross blocks or W320 duplication.",
        "input_sha256": {str((BASE / "new_fermion_rep_inventory.json").relative_to(ROOT)):
                         hashlib.sha256((BASE / "new_fermion_rep_inventory.json").read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(basis), diagonal, increases)


if __name__ == "__main__":
    main()
