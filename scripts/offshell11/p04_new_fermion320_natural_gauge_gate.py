#!/usr/bin/env python3
"""Two-cell cancellation and gauge test for the natural projected W320 ansatz."""
from __future__ import annotations

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from p04_aux330_composition_screen import ETA, gamma_data
from p04_new_fermion320_cross_slice import p32

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SLICE = BASE / "new_fermion320_cross_slice.json"
INVENTORY = BASE / "new_fermion_rep_independent_audit.json"
RANK = BASE / "next_block_rank.json"
LAYOUT_PATH = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "new_fermion320_natural_gauge_gate.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    prior = json.loads(SLICE.read_text())
    inventory = json.loads(INVENTORY.read_text())
    rank = json.loads(RANK.read_text())
    assert prior["passed"] and inventory["passed"] and rank["minimal_auxiliary_gauge_rank"] == 352
    # B->W=a P FB, W->A=b X, A->W=c P Y, W->B=d BF.
    # Each product is a separate coefficient in a different cross-block equation.
    a, b, c, d = map(Fraction, (1, -1, 1, Fraction(-11, 2)))
    original_forward = Fraction(-1)
    projected_forward = Fraction(prior["forward_witness"]["actual_W320_coefficient_after_dividing_by_6"])
    original_reverse = Fraction(270, 11)
    projected_reverse = Fraction(prior["reverse_witness"]["actual_W320_coefficient"])
    assert original_forward + a * b * projected_forward == 0
    assert original_reverse + c * d * projected_reverse == 0

    gamma, charge = gamma_data()
    raw_gauge = [[0] * 32 for _ in range(11)]
    raw_gauge[0][0] = 1  # K_psi(e0) epsilon_0.
    q32 = p32(raw_gauge, gamma)
    q320 = [[raw_gauge[v][s] - q32[v][s] for s in range(32)]
            for v in range(11)]

    def form1_x0(psi, charge_beta, vector_a):
        return ETA[vector_a] * sum(sign * psi[vector_a][s]
                                    for s, (beta, sign) in enumerate(charge)
                                    if beta == charge_beta)

    beta, vector_a = 17, 1
    assert form1_x0(raw_gauge, beta, vector_a) == 0
    gauge_out = form1_x0(q320, beta, vector_a)
    assert gauge_out == Fraction(1, 11)
    assert b * gauge_out == Fraction(-1, 11)
    # K_A is the JOINT image over charges: span_{beta,epsilon}
    # X_beta K_psi(e0)epsilon, rank352.  In this particular form1-X0 copy,
    # every generator has only e0 output because its source v is e0.
    # It is not X_beta(F_old) for one fixed beta.
    assert all(form1_x0([[int(v == 0 and s == e) for s in range(32)]
                         for v in range(11)], beta, vector_a) == 0
               for e in range(32))
    # P320 K_psi has transverse component (eta_a/11) Gamma_a Gamma_0 epsilon,
    # so it intersects K_psi trivially, but this does not determine an
    # enlarged auxiliary-gauge rank because X_beta changes with beta.
    assert q320[0][0] == Fraction(10, 11)
    layout = json.loads(LAYOUT_PATH.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(array["offset"] for array in layout["arrays"] if array["name"] == "BF")
    fb_offset = next(array["offset"] for array in layout["arrays"] if array["name"] == "six_FB")
    with source.open("rb") as file:
        data = mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)
        def bf(alpha, boson, v, s):
            cell = (alpha * 231 + boson) * 352 + 32 * v + s
            return struct.unpack_from("<i", data, offset + 4 * cell)[0]
        def fb(alpha, boson, v, s):
            cell = (alpha * 352 + 32 * v + s) * 231 + boson
            return struct.unpack_from("<i", data, fb_offset + 4 * cell)[0]
        old_boson_quotient = sum(bf(0, 11, v, s) * q320[v][s]
                                 for v in range(11) for s in range(32))
        old_boson_raw_gauge = bf(0, 11, 0, 0)
        old_boson_gauge_fb = [[fb(0, 1, v, s) for s in range(32)]
                              for v in range(11)]
        data.close()
    assert old_boson_gauge_fb == [[3 * int(v == 0 and s == 0)
                                   for s in range(32)] for v in range(11)]
    assert old_boson_raw_gauge == 0
    assert old_boson_quotient == Fraction(-2, 11)
    assert d * old_boson_quotient == 1
    result = {
        "passed": True,
        "ansatz": {"B_to_W": "a P320 FB", "W_to_A": "b X restricted to W320",
                   "A_to_W": "c P320 Y", "W_to_B": "d BF restricted to W320",
                   "coefficients": {"a": str(a), "b": str(b), "c": str(c), "d": str(d)}},
        "cross_cells": {"forward_old": str(original_forward),
                        "forward_new": str(a * b * projected_forward),
                        "reverse_old": str(original_reverse),
                        "reverse_new": str(c * d * projected_reverse),
                        "both_cancel": True},
        "minimal_gauge_test": {"momentum": "e0", "old_gauge_seed": "K_psi(e0) epsilon_0=e0 tensor epsilon_0",
                               "proposed_W_gauge": "P320 K_psi(e0)",
                               "forcing_old_boson_gauge_seed": "h_(0,1) at e0; six_FB charge0=3 K_psi(e0)epsilon0, so B-to-W=a P320 FB/6 forces this W-gauge direction",
                               "auxiliary_copy": "form11 X0", "charge_beta": beta,
                               "transverse_vector": vector_a,
                               "X0_Kpsi_coordinate": "0", "X0_P320_Kpsi_coordinate": str(gauge_out),
                               "forced_bX_coordinate": str(b * gauge_out),
                               "minimal_KA_coordinate": "0",
                               "descends_to_joint_minimal_KA": False,
                               "joint_minimal_KA_rank": 352,
                               "joint_KA_definition": "span of X_beta K_psi(e0)epsilon over all beta,epsilon, not X_beta(F_old) for one beta"},
        "W_to_old_boson_gauge_test": {
            "charge_alpha": 0, "old_gauge_spinor": 0,
            "old_boson_quotient_index": 11,
            "BF_alpha_Kpsi_quotient_coordinate": str(old_boson_raw_gauge),
            "BF_alpha_P320_Kpsi_quotient_coordinate": str(old_boson_quotient),
            "forced_dBF_quotient_coordinate": str(d * old_boson_quotient),
            "descends_to_fixed_old_boson_gauge": False},
        "source_subspace_fact": "Kpsi and P320 Kpsi have zero intersection at e0, so their sum has rank64 in F_old; no rank for an enlarged auxiliary gauge is inferred.",
        "source_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (SLICE, INVENTORY, RANK, LAYOUT_PATH, source)},
        "scope": "Natural projected old-map ansatz and its two cells only. It cancels those cells but fails both W-to-A descent into the 352-dimensional JOINT minimal K_A and W-to-old-boson descent into fixed old gauge at e0. A modified map, larger gauge graph, or different W representation is not excluded."
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result["cross_cells"], result["minimal_gauge_test"])


if __name__ == "__main__":
    main()
