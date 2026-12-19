#!/usr/bin/env python3
"""Joint Spin10-basis gauge/diagonal rank for W320 form-X0 blocks r=1,2,3."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word
from p04_new_fermion1408_gamma2_aa_span import add_row
from p04_new_fermion320_cross_slice import p32

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion320_form_multiblock_gauge.json"


def projected_source(rank, q, source_axes, charge):
    name = f"form{rank}"
    j = gate.INDEX[name].index(source_axes)
    raw = [[Fraction(0) for _ in range(32)] for _ in range(11)]
    for u in range(11):
        spin, sign = gate.y_word(name, j, gate.FORM_ORDERS[q], u)[charge]
        raw[u][spin] += sign
    tracepart = p32(raw, gate.G)
    return [[raw[u][s] - tracepart[u][s] for s in range(32)]
            for u in range(11)]


def return_form_x0(w, target_axes, charge):
    result = Fraction(0)
    for pos, u in enumerate(target_axes):
        other = tuple(x for x in target_axes if x != u)
        action = product(gate.C, word(gate.G, other))
        sign = gate.ETA[u] * (-1 if pos % 2 else 1)
        for spin, value in enumerate(w[u]):
            if value and action[spin][0] == charge:
                result += value * sign * action[spin][1]
    return result


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    rows = {row["target"]: row for row in inventory["rows"]}
    results = []
    for rank in (1, 2, 3):
        name = f"form{rank}"
        source_axes = (0,) + tuple(range(1, rank))
        spatial_targets = list(itertools.combinations(range(1, 11), rank))
        basis = {}
        witnesses = []
        checked = 0
        for alpha in range(32):
            maps = [projected_source(rank, q, source_axes, alpha)
                    for q in range(6)]
            for beta in range(32):
                for target_axes in spatial_targets:
                    row = tuple(return_form_x0(w, target_axes, beta) for w in maps)
                    if add_row(basis, row):
                        witnesses.append({
                            "source_charge": alpha, "return_charge": beta,
                            "gauge_source_form_axes": list(source_axes),
                            "spatial_target_form_axes": list(target_axes),
                            "six_raw_order_responses": [str(x) for x in row],
                        })
                    checked += 1
        diagonal_axes = tuple(range(1, rank + 1))
        diagonal = [return_form_x0(projected_source(rank, q, diagonal_axes, 0),
                                   diagonal_axes, 0) for q in range(6)]
        augmented = {k: v.copy() for k, v in basis.items()}
        diagonal_survives = add_row(augmented, diagonal)
        hom = rows[{1: "form11", 2: "form55", 3: "form165"}[rank]]
        assert hom["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
        assert hom["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == {1: 2, 2: 3, 3: 3}[rank]
        results.append({
            "source_copy": f"form{rank}-X0",
            "source_gauge_axis_representative": list(source_axes),
            "spatial_target_forms": len(spatial_targets),
            "all_charge_target_cells_checked": checked,
            "exact_gauge_response_rank_in_six_raw_orders": len(basis),
            "gauge_kernel_dimension": 6 - len(basis),
            "independent_gauge_rows": witnesses,
            "pair00_spatial_diagonal_functional": [str(x) for x in diagonal],
            "gauge_compatible_diagonal_repair_possible": diagonal_survives,
            "source_Hom_after_P320": hom["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"],
        })
    result = {
        "passed": True,
        "momentum": "e0",
        "auxiliary": "original frozen ten-copy A",
        "representation": "one additional W320 copy per tested source/target form block",
        "blocks": results,
        "Spin10_basis_orbit_argument": "Each gauge source form with one time leg and fixed spatial rank is related by a signed spatial permutation to the tested representative. The typed P320, old-Y and X0 maps are Spin10-equivariant; therefore all-charge zero on one representative implies zero on every coordinate basis form of that rank.",
        "scope": "Complete all-charge source-gauge rank and pair00 spatial diagonal functional for three separate form-X0 blocks. No mixed inter-copy A-A, old-boson cross closure, W gauge stability or full off-shell result.",
        "input_sha256": {str((BASE / "new_fermion_rep_inventory.json").relative_to(ROOT)):
                         hashlib.sha256((BASE / "new_fermion_rep_inventory.json").read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print([(x["source_copy"], x["exact_gauge_response_rank_in_six_raw_orders"],
            x["gauge_compatible_diagonal_repair_possible"])
           for x in results])


if __name__ == "__main__":
    main()
