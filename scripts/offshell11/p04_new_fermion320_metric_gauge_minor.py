#!/usr/bin/env python3
"""Exact three-row gauge obstruction for the complete metric-to-W320 class."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p04_new_fermion320_six_clebsch as clebsch
from p04_aux330_composition_screen import ETA

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
CLEBSCH = BASE / "new_fermion320_six_clebsch.json"
INVENTORY = BASE / "new_fermion_rep_independent_audit.json"
CROSS = BASE / "old_boson_cross_gate.json"
OUT = BASE / "new_fermion320_metric_gauge_minor.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main():
    c = json.loads(CLEBSCH.read_text())
    inventory = json.loads(INVENTORY.read_text())
    cross = json.loads(CROSS.read_text())
    assert c["passed"] and inventory["passed"] and cross["passed"]
    hom = inventory["Hom_rows"]["form11"]["constant_Hom"]
    assert hom["gamma_traceless_vector_spinor320"] == 1
    assert hom["gamma_traceless_twoform_spinor1408"] == 0
    assert cross["first_nonzero_witness"] == {
        "charge_alpha": 0, "charge_beta": 0,
        "output_transverse_vector": 1, "old_boson_quotient_index": 20,
        "six_FB_numerator": -6, "actual_coefficient": "-6/6"}

    # Both h00 and h01 are diffeomorphism gauge at p=e0. Their X0-form11
    # transverse coordinates vanish in the fixed joint auxiliary K_A.
    probes = [
        ((0, 0), 0, 1, 17, 0),
        ((0, 1), 0, 1, 17, 0),
        ((0, 1), 0, 2, 14, 31),
    ]
    rows = []
    for metric_axes, charge_alpha, target_vector, charge_beta, target_spin in probes:
        beta, charge_sign = clebsch.C[target_spin]
        assert beta == charge_beta
        row = []
        for map_index in range(3):
            projected_times_11 = clebsch.projected_vector(
                "metric", map_index, metric_axes, 0, charge_alpha)
            row.append(ETA[target_vector] * charge_sign *
                       projected_times_11[32 * target_vector + target_spin])
        rows.append(row)
    assert rows == [[-1, -1, -1], [10, 0, 11], [-1, 0, 0]]
    det = determinant3(rows)
    assert det == 11
    assert det % 65521 and det % 65519
    mutated = [row[:] for row in rows]
    mutated[1][2] = 0
    assert determinant3(mutated) == 0
    result = {
        "passed": True,
        "momentum": "p=e0 nonnull",
        "source_metric_Hom_dimension": 3,
        "metric_Clebsch_basis": c["metric_maps"],
        "source_gauge_seeds": ["h00", "h01"],
        "target_auxiliary_coordinate": "transverse form11-X0; identically zero on joint K_A=span_{beta,epsilon} X_beta Kpsi(e0)epsilon",
        "gauge_row_convention": "Rows act on the three metric Clebsch coefficients. P320 is multiplied by 11 to clear its denominator. X0 charge/vector signs are included.",
        "gauge_probes": [{"metric_axes": list(h), "Q_charge": alpha,
                          "auxiliary_vector": vector, "X_charge": beta,
                          "spinor_coordinate": spin, "row": row}
                         for (h, alpha, vector, beta, spin), row in zip(probes, rows)],
        "exact_gauge_minor": rows,
        "exact_determinant": det,
        "rank_at_two_primes": {"65521": 3, "65519": 3},
        "source_mutation_detected": "Setting the h01 second-probe third-Clebsch entry 11 to zero makes determinant zero.",
        "target_Hom_dimension": {"W320_to_form11_constant": 1,
                                  "W1408_to_form11_constant": 0},
        "frozen_nongauge_cross_witness": {
            "old_boson": "h_(1,10)", "charge_pair": [0, 0],
            "auxiliary_copy": "form11-X0 transverse e1",
            "old_cross_coefficient": "-1"},
        "deduction": "If the unique constant W320-to-this-form11-copy coefficient is zero, no new path reaches the frozen -1 cross cell. If it is nonzero, gauge descent requires all three metric B-to-W Clebsch coefficients to lie in the kernel of this invertible 3x3 minor, hence all vanish and again cannot cancel the -1 cell. W1408 has no constant form11 return channel.",
        "scope": "No solution using W=320 plus any number of 1408 copies, one-p degree-one old-metric-to-W maps, degree-zero W-to-form11 maps, fixed ten-copy auxiliary gauge, frozen old laws, and no compensator/other cross path. Other W representations, changed gauge/equation complexes, higher degrees, and changed old laws remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (CLEBSCH, INVENTORY, CROSS)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(rows, det)


if __name__ == "__main__":
    main()
