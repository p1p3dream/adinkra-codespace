#!/usr/bin/env python3
"""Explicit all-charge-gauge-compatible W320 form11-X0 diagonal repair."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_w1408_old_affine_form11_aa import aa_entry
from p04_w320_form11_source_gauge import projected_source, return_vector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion320_form11_source_gauge.json"
FROZEN = BASE / "all11_gauge_solution.json"
OUT = BASE / "new_fermion320_form11_repair.json"
SCALE = Fraction(154, 9)


def main():
    gate = json.loads(SOURCE.read_text())
    assert gate["exact_gauge_response_rank"] == 1
    assert all(Fraction(row["six_order_gauge_response"][2]) == 0
               for row in gate["independent_gauge_rows"])
    gauge_cells = 0
    for source_charge in range(32):
        w = projected_source(2, 0, source_charge)
        for return_charge in range(32):
            values = return_vector(w, return_charge)
            assert not any(values[1:])
            gauge_cells += 10
    old = json.loads(FROZEN.read_text())
    old_coeff = [Fraction(x) for x in next(item for item in old["per_irrep"]
                                        if item["irrep"] == "form1")["coefficient_matrix"][0]]
    old_diag = [aa_entry(old_coeff, i, i) for i in range(1, 11)]
    new_diag = [SCALE * return_vector(projected_source(2, i, 0), 0)[i]
                for i in range(1, 11)]
    assert old_diag == [Fraction(-27)] * 10
    assert new_diag == [Fraction(28)] * 10
    result = {
        "passed": True,
        "auxiliary": "original frozen ten-copy A",
        "added_fermion": "separate W320 copy with source only from form11-X0 and return only to form11-X0",
        "source_raw_old_Y_order": 2,
        "source_coefficient": str(SCALE),
        "all_charge_pairs": 1024,
        "spatial_gauge_response_cells_zero": gauge_cells,
        "old_pair00_spatial_diagonal": "-27",
        "new_pair00_spatial_diagonal": "28",
        "combined_pair00_spatial_diagonal": "1",
        "spatial_basis_vectors_checked": 10,
        "wrong_order_one_gauge_mutation_detected": any(
            Fraction(row["six_order_gauge_response"][1])
            for row in gate["independent_gauge_rows"]),
        "scope": "Exact all-charge minimal-gauge preservation and pair00 spatial form11-X0 diagonal repair by one additional W320 copy. The full form11 block, other A-A irreps, old-boson cross blocks and off-shell closure remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (SOURCE, FROZEN)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(gauge_cells, old_diag[0], new_diag[0])


if __name__ == "__main__":
    main()
