#!/usr/bin/env python3
"""Independent orthonormal-frame and zero-momentum W320 second-jet replay."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SYMBOL = DIR / "symbol320.json"
JET = DIR / "jet320.json"
CHARACTER = DIR / "character.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
OUT = DIR / "320_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    sym = json.loads(SYMBOL.read_text())
    jet = json.loads(JET.read_text())
    character = json.loads(CHARACTER.read_text())
    assert sym["passed"] and jet["passed"] and character["passed"]
    raw = GAMMA.read_bytes()
    assert raw[:8] == b"SQPGATE1"
    g = np.array(struct.unpack_from("<11264h", raw, 72), dtype=np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    eye = np.eye(32, dtype=np.int64)
    assert np.array_equal(c @ c, -eye) and np.array_equal(c.T, -c)
    physical = json.loads(SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * g[int(axis)] for axis, phase in row.items())
         for row in physical]
    gam = [g[1]+g[6], g[1]-g[6]] + h
    eta = [1, -1] + [1]*9
    for a in range(11):
        for b in range(11):
            expected = (2*eta[a]*eye if a == b else np.zeros((32,32), dtype=complex))
            assert np.array_equal(gam[a]@gam[b]+gam[b]@gam[a], expected)
    # C identifies the two contragredient spinor slots. The vector slot
    # must separately be raised with eta_a.
    gamma_dual = [c @ x @ (-c) for x in gam]
    source_trace_checks = 0
    jet_cells = 0
    scalar = 0j
    source_u = [np.zeros((32,32), dtype=complex) for _ in range(11)]
    first_mutation = None
    selected_coefficient = None
    for ext in itertools.combinations(range(11), 4):
        product = np.eye(32, dtype=np.int64)
        for a in ext:
            product = product @ gam[a]
        b4 = c @ product
        assert np.array_equal(b4.T, -b4)
        u = [np.zeros((32,32), dtype=complex) for _ in range(11)]
        for pos, axis in enumerate(ext):
            triple = np.eye(32, dtype=np.int64)
            for other in ext[:pos] + ext[pos+1:]:
                triple = triple @ gam[other]
            u[axis] = eta[axis] * (-1 if pos & 1 else 1) * (c @ triple)
        tr = sum((eta[a] * gamma_dual[a] @ u[a] for a in range(11)),
                 np.zeros((32,32), dtype=complex))
        assert np.array_equal(tr, 4*b4)
        projected = [11*u[a]-gamma_dual[a]@tr for a in range(11)]
        projected_trace = sum((eta[a]*gamma_dual[a]@projected[a] for a in range(11)),
                              np.zeros((32,32), dtype=complex))
        assert not np.any(projected_trace)
        source_trace_checks += 11*1024
        if ext == (2,3,4,5):
            for a, test in enumerate(projected):
                hits = np.argwhere(test)
                if len(hits):
                    row, col = map(int, hits[0])
                    selected_coefficient = [list(ext), a, row, col,
                                            int(test[row,col].real), int(test[row,col].imag)]
                    break
        # This is J_ab=(D_a D_b A)|_0, not the coefficient in
        # +(1/2) theta_a theta_b. The latter differs by a global sign
        # for left Grassmann derivatives.
        e = 1
        for a in ext:
            e *= eta[a]
        j = e * (-c) @ b4 @ c
        assert np.array_equal(j.T, -j)
        jet_cells += int(np.count_nonzero(j))
        scalar += sum(b4[a,b]*j[a,b] for a in range(32) for b in range(a+1,32))
        for a in ext:
            source_u[a] += u[a] @ j
        if first_mutation is None:
            hit = np.argwhere(j)
            a, b = map(int, hit[0])
            if a > b:
                a, b = b, a
            changed = np.zeros((32,32), dtype=complex)
            changed[a,b], changed[b,a] = 1, -1
            first_mutation = [u[a]@changed for a in range(11)]
    assert source_trace_checks == sym["all_330_fourform_gamma_trace_checks"] == 3717120
    assert selected_coefficient == sym["nonzero_320_coefficient_witness"]
    assert jet_cells == jet["second_jet_nonzero_cells"] == 10560
    assert scalar == jet["L330_second_jet_value"] == 5280
    trace = sum((eta[a] * gamma_dual[a] @ source_u[a] for a in range(11)),
                np.zeros((32,32), dtype=complex))
    assert np.count_nonzero(trace) == jet["gamma_trace_nonzero_cells"] == 32
    assert all(not np.any(11*source_u[a]-gamma_dual[a]@trace) for a in range(11))
    wrong_trace = sum((eta[a] * gamma_dual[a] @ first_mutation[a] for a in range(11)),
                      np.zeros((32,32), dtype=complex))
    mutation = sum(int(np.count_nonzero(11*first_mutation[a]-gamma_dual[a]@wrong_trace))
                   for a in range(11))
    assert mutation == jet["jet_cell_mutation_projected_nonzero_cells"] == 22
    assert character["spinor_tensor_fourform"]["10001"] == 320
    report = {
        "schema": "strict-fourform330-d1-320-independent-audit-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in
                     (SYMBOL, JET, CHARACTER, GAMMA, SCREEN)},
        "orthonormal_frame": "Gamma_+=(g1+g6), Gamma_-=(g1-g6), nine screened transverse; eta=(+,-,+^9)",
        "charge_inverse": "C^-1=-C; both spinor slots raised in J_E, vector slot eta_a in U_a",
        "all_330_source_gamma_trace_entries": source_trace_checks,
        "zero_momentum_second_jet_nonzero_cells": jet_cells,
        "second_jet_gamma_trace_cells": int(np.count_nonzero(trace)),
        "second_jet_projected_320_nonzero_cells": 0,
        "upper_pair_L330_value": int(scalar.real),
        "single_jet_cell_mutation_projected_nonzero_cells": mutation,
        "jet_sign_convention": "J_ab denotes D_a D_b A at theta=0. With A=(+1/2)sum J_ab theta_a theta_b and left derivatives, the coefficient matrix has opposite sign, so L330=-5280; nonfactorization is unchanged.",
        "scope": "Exact p=0 quadratic-theta symbol nonfactorization of W320 projected first-D constraint. No nonzero-momentum O-lift, old C_sigma membership, Fhat scalar primitive, or physical-head conclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "L330": int(scalar.real), "mutation": mutation}))


if __name__ == "__main__":
    main()
