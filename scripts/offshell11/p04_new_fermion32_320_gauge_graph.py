#!/usr/bin/env python3
"""Exact old-metric gauge graph for the mixed 32+320 correction."""
from __future__ import annotations

import hashlib
import itertools
import json
import mmap
import struct
from pathlib import Path

from p04_new_fermion320_cross_slice import inclusion
import p04_new_fermion320_six_clebsch as w320
import p04_new_fermion32_320_mixed_gauge as mixed

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
MIXED = BASE / "new_fermion32_320_mixed_gauge.json"
C_MODE = BASE / "aux_c_mode_gauge_lift.json"
LAYOUT_PATH = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "new_fermion32_320_gauge_graph.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    m = json.loads(MIXED.read_text())
    c = json.loads(C_MODE.read_text())
    assert m["passed"] and c["passed"]
    assert m["coefficient_vector"] == ["1/2", "1/2", "-1/2", "0", "1/22"]
    assert c["raw_nonzero_coordinates"] == {"('form1_X0', (0,))": -32}
    checked = 0
    transverse_nonzero = 0
    longitudinal_nonzero = 0
    h00_diagonal = []
    for u in range(11):
        axes = (0, u)
        tensor = w320.seed("metric", axes)
        for charge in range(32):
            projected = [w320.projected_vector("metric", k, axes, 0, charge)
                         for k in range(3)]
            spinor = mixed.source32(1, tensor, 0, charge)
            lifted = inclusion([spinor.get(i, 0) for i in range(32)], w320.G)
            # 22 times the actual diagonal embedding iota(U): the 320 part
            # is (U0+U1-U2) after clearing P320's denominator 11; the 32
            # part is j(U32_1).  Every entry is integral.
            for v in range(11):
                for spin in range(32):
                    value = (projected[0][32 * v + spin]
                             + projected[1][32 * v + spin]
                             - projected[2][32 * v + spin]
                             + lifted[v][spin])
                    checked += 1
                    if v:
                        transverse_nonzero += bool(value)
                    elif value:
                        longitudinal_nonzero += 1
                    if u == 0 and v == 0:
                        h00_diagonal.append((charge, spin, value))
    assert checked == 11 * 32 * 11 * 32
    assert transverse_nonzero == 0
    assert longitudinal_nonzero == 352
    assert all(value == (-11 if charge == spin else 0)
               for charge, spin, value in h00_diagonal)

    layout = json.loads(LAYOUT_PATH.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    boson_quotient = [i for i, (a, b) in enumerate(
        itertools.combinations_with_replacement(range(11), 2)) if a > 0]
    boson_quotient += [66 + i for i, (a, b, c) in enumerate(
        itertools.combinations(range(11), 3)) if a > 0]
    assert len(boson_quotient) == 175
    bf_cells = 0
    bf_nonzero = 0
    with source.open("rb") as file:
        data = mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)
        for charge in range(32):
            for gauge_spin in range(32):
                for boson in boson_quotient:
                    index = (charge * 231 + boson) * 352 + gauge_spin
                    value = struct.unpack_from("<i", data, offset + 4 * index)[0]
                    bf_cells += 1
                    bf_nonzero += bool(value)
        data.close()
    assert bf_cells == 32 * 32 * 175 and bf_nonzero == 0
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "candidate_W": "W320 plus W32, diagonally embedded into a second F_old=V tensor S",
        "gauge_graph": "K_W=span of U_alpha K_B(e0) over all 32 charges and 11 metric diffeomorphism gauge basis vectors h0u; old threeform-gauge source U is set to zero in this bounded test",
        "diagonal_embedding": "iota(w,chi)=w+j chi, j_u=eta_u Gamma_u chi",
        "embedding_scale": "22 times actual U, integer arithmetic",
        "old_metric_gauge_input_cells": checked,
        "embedded_old_fermion_transverse_nonzero": transverse_nonzero,
        "embedded_old_fermion_longitudinal_nonzero": longitudinal_nonzero,
        "h00_charge_to_spinor_block": "-11 I_32 after scale22; K_W rank32",
        "old_BF_Kpsi_quotient_cells": bf_cells,
        "old_BF_Kpsi_quotient_nonzero": bf_nonzero,
        "W_to_A_gauge": "The chosen W-to-A map has image only in form11-X0; its mixed gauge residual is longitudinal e0 and the exact C-mode lift proves pure e0 lies in full joint K_A.",
        "W_to_old_B_gauge": "Choosing BF composed with iota maps K_W into old Kpsi and hence old B gauge, with 179200 exact quotient zero cells.",
        "scope": "Gauge graph and return descent at p=e0 for the displayed mixed metric-source/form11-target maps only. No old threeform-to-W map, reverse cross cancellation, other auxiliary copies, B-to-B or A-to-A closure is claimed.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (MIXED, C_MODE, LAYOUT_PATH, source)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checked, transverse_nonzero, longitudinal_nonzero, bf_cells, bf_nonzero)


if __name__ == "__main__":
    main()
