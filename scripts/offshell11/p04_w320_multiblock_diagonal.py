#!/usr/bin/env python3
"""Exact four-block diagonal repair preflight with separate W320 copies."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import word

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
FROZEN = BASE / "all11_gauge_solution.json"
GAUGE = BASE / "new_fermion320_form_multiblock_gauge.json"
HOOK = BASE / "new_fermion320_gamma2_hook_repair.json"
OUT = BASE / "new_fermion320_multiblock_diagonal.json"
CHOICES = {
    1: ([0, 0, 1, 0, 0, 0], Fraction(154, 9)),
    2: ([1, 0, 1, 0, 0, 0], Fraction(-77, 128)),
    3: ([1, 0, -1, 0, 0, 0], Fraction(-583, 84)),
}


def raw_old_diagonal(rank, q):
    name = f"form{rank}"
    spatial = tuple(range(1, rank + 1))
    j = gate.INDEX[name].index(spatial)
    total = Fraction(0)
    for pos, u in enumerate(spatial):
        spin, ysign = gate.y_word(name, j, gate.FORM_ORDERS[q], u)[0]
        other = tuple(x for x in spatial if x != u)
        beta, xsign = product(gate.C, word(gate.G, other))[spin]
        if beta == 0:
            total += ysign * xsign * gate.ETA[u] * (-1 if pos % 2 else 1)
    return total


def main():
    frozen = json.loads(FROZEN.read_text())
    gauge = json.loads(GAUGE.read_text())
    hook = json.loads(HOOK.read_text())
    assert hook["all_pure_hook_AA_residuals_zero_mod_KA_hook"]
    blocks = []
    for rank in (1, 2, 3):
        data = next(item for item in gauge["blocks"]
                    if item["source_copy"] == f"form{rank}-X0")
        directions, scale = CHOICES[rank]
        direction = [Fraction(x) for x in directions]
        assert all(sum(Fraction(x) * d for x, d in
                       zip(row["six_raw_order_responses"], direction)) == 0
                   for row in data["independent_gauge_rows"])
        old_coeff = [Fraction(x) for x in next(item for item in frozen["per_irrep"]
                                             if item["irrep"] == f"form{rank}")["coefficient_matrix"][0]]
        raw = [raw_old_diagonal(rank, q) for q in range(6)]
        old_value = sum(x * y for x, y in zip(old_coeff, raw))
        projected = [Fraction(x) for x in data["pair00_spatial_diagonal_functional"]]
        new_value = scale * sum(x * y for x, y in zip(direction, projected))
        assert old_value + new_value == 1
        blocks.append({
            "source_and_target_copy": f"form{rank}-X0",
            "raw_six_order_source_direction": [str(x) for x in direction],
            "coefficient": str(scale),
            "old_pair00_spatial_diagonal": str(old_value),
            "new_W320_pair00_spatial_diagonal": str(new_value),
            "combined_diagonal": "1",
            "all_charge_gauge_response_zero_by_complete_rank_rows": True,
            "spatial_basis_size": {1: 10, 2: 45, 3: 120}[rank],
        })
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "auxiliary": "original frozen ten-copy A",
        "four_diagonal_blocks": blocks + [{
            "source_and_target_copy": "hook429",
            "W320_source": "explicit 16-order vector in new_fermion320_gamma2_hook_repair.json",
            "W1408_M_coefficient": "1/3",
            "all_605_projected_pure_hook_sources_zero_mod_KA": True,
        }],
        "displayed_fermion_copies": {"W320": 4, "W1408": 1},
        "displayed_new_fermion_dimension": 4 * 320 + 1408,
        "copy_count_minimality": "not claimed",
        "scope": "Joint diagonal and pure-hook block preflight with separate new fermion copies. Gauge compatibility is all-charge for each isolated form-X0 block and fixed pair00 necessary hook quotient for the hook copy. Offdiagonal A-A, other A copies, W gauge stability, old-boson cross blocks and full closure remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (FROZEN, GAUGE, HOOK)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print([(x["source_and_target_copy"], x.get("old_pair00_spatial_diagonal"),
            x.get("new_W320_pair00_spatial_diagonal")) for x in blocks])


if __name__ == "__main__":
    main()
