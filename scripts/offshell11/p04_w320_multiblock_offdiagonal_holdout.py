#!/usr/bin/env python3
"""Exact cross-copy A-A holdout for the displayed four-W320 plus W1408 repair."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_hook_fixed_rank import COORDS

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
FROZEN = BASE / "all11_gauge_solution.json"
DIAGONAL = BASE / "new_fermion320_multiblock_diagonal.json"
OUT = BASE / "new_fermion320_multiblock_offdiagonal_holdout.json"


def main():
    frozen = json.loads(FROZEN.read_text())
    diagonal = json.loads(DIAGONAL.read_text())
    assert diagonal["passed"]
    coeff = [Fraction(x) for x in next(item for item in frozen["per_irrep"]
                                        if item["irrep"] == "form1")["coefficient_matrix"][0]]
    source_axis = 1
    target_hook = (1, 0, 1)
    old = Fraction(0)
    parts = []
    for q, value in enumerate(coeff):
        contribution = Fraction(0)
        for u in range(11):
            spin, ysign = gate.y_word("form1", source_axis,
                                      gate.FORM_ORDERS[q], u)[0]
            contribution += value * ysign * H(*target_hook, u, spin).get(0, 0)
        old += contribution
        parts.append(contribution)
    assert old == -729
    gauge_values = [H(*target_hook, 0, eps) for eps in range(32)]
    assert all(not row for row in gauge_values)
    # The four displayed W320 copies are paired separately to hook429,
    # form11-X0, form55-X0, form165-X0. The hook copy has no source from
    # form11-X0, while the form11 copy returns only to form11-X0.
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "auxiliary": "original frozen ten-copy A",
        "source_copy": "form11-X0",
        "source_coordinate": "spatial vector e1",
        "target_copy": "hook429",
        "target_coordinate": list(target_hook),
        "old_X0Y0_return_order_contributions": [str(x) for x in parts],
        "old_X0Y0_cross_coefficient": str(old),
        "all_32_hook_target_coordinate_gauge_rows_zero": True,
        "displayed_new_path_cross_coefficient": "0 by separate source/return copy support",
        "translation_cross_coefficient": "0 because source and target are distinct A summands",
        "exact_ungauged_cross_residual": str(old),
        "full_pair00_AA_closure_for_displayed_multiblock_repair": False,
        "scope": "One exact offdiagonal auxiliary-block quotient cell rejects the displayed four-W320 plus W1408 diagonal repair as full pair00 closure. Coupled source/return copies or other intertwiners could cancel it; this is not a universal no-go.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (FROZEN, DIAGONAL)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(old, parts)


if __name__ == "__main__":
    main()
