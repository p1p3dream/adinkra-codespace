#!/usr/bin/env python3
"""Exact necessary hook-return gauge screen for the smallest second fermion W320."""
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
OUT = BASE / "new_fermion320_gamma2_composite_gauge.json"
CHANNELS = ([("hook2", 0, q) for q in range(4)] +
            [("form3", 0, q) for q in range(6)] +
            [("form1", 1, q) for q in range(6)])


def candidate_old_fermions(eps, beta):
    out = [[0] * 352 for _ in CHANNELS]
    for channel, (name, kind, q) in enumerate(CHANNELS):
        orders = gate.HOOK_ORDERS if name == "hook2" else gate.FORM_ORDERS
        for source_kind, j, x in gate.sources(name, eps, beta):
            if source_kind == kind:
                gate.accumulate_y(out[channel], name, j, orders[q], 0, x)
    return out


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    rows = {row["target"]: row for row in inventory["rows"]}
    assert [(rows[name]["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"])
            for name in ("hook2", "form165", "form11")] == [3, 3, 2]
    assert rows["hook2"]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    assert rows["hook2"]["constant_Hom"]["S32"] == 0
    gauge = np.zeros((605, 1024), dtype=np.int64)
    xcols = []
    for field in range(352):
        v, spin = divmod(field, 32)
        xcols.append({row: value for row, key in enumerate(COORDS)
                      if (value := H(*key, v, spin).get(0, 0))})
    for eps in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, eps).items():
                gauge[row, eps * 32 + beta] = value
    quotient = gauge_basis(gauge)
    basis = {}
    witnesses = []
    nonzero_rows = 0
    for eps in range(32):
        for beta in range(32):
            old_f = candidate_old_fermions(eps, beta)
            outputs = [dict() for _ in CHANNELS]
            for j, x in enumerate(old_f):
                for field, value in enumerate(x):
                    if not value:
                        continue
                    for row, coeff in xcols[field].items():
                        outputs[j][row] = outputs[j].get(row, 0) + value * coeff
            reduced = [reduce_mod_gauge({COORDS[row]: value for row, value in y.items()
                                         if value}, quotient) for y in outputs]
            for target in sorted(set().union(*(set(x) for x in reduced))):
                row = tuple(x.get(target, 0) for x in reduced)
                if not any(row):
                    continue
                nonzero_rows += 1
                if add_row(basis, row):
                    witnesses.append({
                        "old_gauge_spinor": eps, "X_charge": beta,
                        "hook_target": list(COORDS[target]),
                        "channel_values": [str(x) for x in row],
                    })
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "fermion_representation": "W320=ker gamma_trace in V tensor S",
        "source_channel_order": [[name, kind, q] for name, kind, q in CHANNELS],
        "source_Hom_dimensions_after_P320": {"hook2": 3, "form165-X0": 3, "form11-X1": 2},
        "constant_W320_to_hook_Hom": 1,
        "X_hook_restricted_P32_zero_by_Hom": True,
        "raw_order_columns": len(CHANNELS),
        "joint_KA_generators_checked": 1024,
        "nonzero_hook_quotient_response_rows": nonzero_rows,
        "exact_composite_gauge_response_rank": len(basis),
        "composite_gauge_kernel_dimension": len(CHANNELS) - len(basis),
        "independent_response_witnesses": witnesses,
        "scope": "Complete fixed pair00 necessary hook-quotient gauge screen for the raw 16 old-Y words projected to W320. Projection is invisible after the unique hook return because Hom(S32,hook429)=0. This is not a full W gauge graph or all-charge closure.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (BASE / "new_fermion_rep_inventory.json",
                                      BASE / "all11_gauge_solution.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(basis), nonzero_rows, len(witnesses))


if __name__ == "__main__":
    main()
