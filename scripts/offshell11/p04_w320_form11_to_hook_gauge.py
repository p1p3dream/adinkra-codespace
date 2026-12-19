#!/usr/bin/env python3
"""All-charge gauge kernel for coupled form11-X0 to W320 to hook429."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import add_row, reduce_mod_gauge
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import COORDS

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion320_form11_to_hook_gauge.json"


def old_f_vectors(source_axis, charge):
    out = [[0] * 352 for _ in range(6)]
    for q, order in enumerate(gate.FORM_ORDERS):
        for u in range(11):
            spin, sign = gate.y_word("form1", source_axis, order, u)[charge]
            out[q][32 * u + spin] += sign
    return out


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    rows = {item["target"]: item for item in inventory["rows"]}
    assert rows["form11"]["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == 2
    assert rows["hook2"]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    gauge = np.zeros((605, 1024), dtype=np.int64)
    for eps in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, eps).items():
                gauge[row, eps * 32 + beta] = value
    quotient = gauge_basis(gauge)
    basis = {}
    witnesses = []
    checks = 0
    for return_charge in range(32):
        xcols = []
        for field in range(352):
            v, spin = divmod(field, 32)
            xcols.append({row: value for row, key in enumerate(COORDS)
                          if (value := H(*key, v, spin).get(return_charge, 0))})
        for source_charge in range(32):
            source = old_f_vectors(0, source_charge)
            outputs = [dict() for _ in range(6)]
            for q, vector in enumerate(source):
                for field, value in enumerate(vector):
                    if value:
                        for row, xvalue in xcols[field].items():
                            outputs[q][COORDS[row]] = outputs[q].get(COORDS[row], 0) + value * xvalue
            reduced = [reduce_mod_gauge(out, quotient) for out in outputs]
            for target_index in sorted(set().union(*(set(x) for x in reduced))):
                row = tuple(out.get(target_index, 0) for out in reduced)
                if add_row(basis, row):
                    witnesses.append({
                        "source_charge": source_charge,
                        "return_charge": return_charge,
                        "hook_target": list(COORDS[target_index]),
                        "six_raw_order_responses": [str(x) for x in row],
                    })
                checks += 1
    result = {
        "passed": True,
        "source_copy": "form11-X0",
        "target_copy": "hook429",
        "new_fermion": "W320",
        "momentum": "e0",
        "source_gauge_basis": "time vector e0, whose coefficient is C_{X_charge,old_gauge_spinor}",
        "all_source_return_charge_pairs": 1024,
        "nonzero_or_zero_quotient_rows_examined": checks,
        "exact_gauge_response_rank_in_six_raw_orders": len(basis),
        "gauge_kernel_dimension_in_six_raw_orders": 6 - len(basis),
        "independent_gauge_response_witnesses": witnesses,
        "scope": "Complete all-charge necessary hook-target gauge screen for one form11-X0 source and unique W320-to-hook return. The spatial source A-A transfer and other source copies are separate. P320 is invisible after hook X because Hom(S32,hook429)=0.",
        "input_sha256": {str((BASE / "new_fermion_rep_inventory.json").relative_to(ROOT)):
                         hashlib.sha256((BASE / "new_fermion_rep_inventory.json").read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(basis), checks, witnesses)


if __name__ == "__main__":
    main()
