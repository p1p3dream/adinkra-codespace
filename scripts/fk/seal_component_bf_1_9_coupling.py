#!/usr/bin/env python3
"""Exact one-charge action/gauge control and full diagonal input ranks for 1/9 BF."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_component_bf_3_7_first_gate import AXES, quadratic_zero, rank
from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, inertia, sha


def seal(euler, homotopy, ledger):
    bound = json.loads(ledger.read_bytes())["inputs_sha256"]
    assert sha(euler) == bound["Euler"] and sha(homotopy) == bound["fermionic_homotopy"]
    eo, _ = header(euler, b"EQSUSYP1", "<6IQ4i")
    ho, _ = header(homotopy, b"FERMEUH1", "<6I2Q")
    E = np.memmap(euler, dtype="<i2", mode="r", offset=eo+2*66*(B+1)**2,
                  shape=(D, F, F)).astype(np.int64)
    J = np.memmap(homotopy, dtype="<i2", mode="r", offset=ho+2*D*F*F,
                  shape=(len(PAIRS), F, F))

    # D(p) is contraction of the dual bivector by the actual covector p.
    pairs = list(combinations(AXES, 2))
    dot = np.zeros((D, D, len(pairs)), dtype=np.int64)
    for k, (i, j) in enumerate(pairs):
        dot[i, j, k] = 1
        dot[j, i, k] = -1
    for d in (dot[0], dot[0]+dot[1]):
        assert rank(d) == D-1

    # L_A(v)=v tensor s, s chosen as the first spinor coordinate for this control.
    la = np.zeros((F, D), dtype=np.int64)
    la[np.arange(D)*S, np.arange(D)] = 1
    lc = la @ dot
    ma = -la.T @ E
    mc = np.stack([ma[i, j] for i, j in pairs])
    assert np.array_equal(dot @ mc, ma)
    for i in AXES:
        for j in AXES[i:]:
            a = -dot[i].T @ ma[j] - lc[i].T @ E[j]
            if i != j:
                a += -dot[j].T @ ma[i] - lc[j].T @ E[i]
            assert not a.any()
    gb = np.eye(D, dtype=np.int64)
    gf = np.eye(F, dtype=np.int64).reshape(F, D, S).transpose(1, 0, 2)
    assert np.array_equal(la @ gb, gf[:, :, 0].T)
    # G_C is the original wedge gauge in dual coordinates, the contraction
    # from trivectors to bivectors, up to an overall sign.
    pair_indices = {w: k for k, w in enumerate(pairs)}
    triples = list(combinations(AXES, 3))
    gc = np.zeros((D, len(pairs), len(triples)), dtype=np.int64)
    for j, tri in enumerate(triples):
        for pos, i in enumerate(tri):
            gc[i, pair_indices[tri[:pos]+tri[pos+1:]], j] = (-1)**pos
    noether = {
        "D_G_C": quadratic_zero(dot, gc),
        "L_C_G_C": quadratic_zero(lc, gc),
        "M_A_G_psi": quadratic_zero(ma, gf),
        "D_M_C_G_psi": quadratic_zero(dot @ mc, gf),
    }
    # The last equality checks M_C G_psi lands in the C gauge kernel; saturation
    # of the polynomial exterior gauge is a separate proof.
    old_correction = 2*(la @ ma + lc @ mc)
    assert np.array_equal(old_correction, -4*la @ la.T @ E)
    sub = old_correction[0, S:, S:]
    assert rank(sub) == 10
    wrong_mc = mc.copy()
    i, j = np.argwhere(mc)[0]
    wrong_mc[i, j] *= -1
    mutation = int(np.count_nonzero(dot @ wrong_mc - ma))
    assert mutation
    quotient_inertias = []
    for i, (a, b) in enumerate(PAIRS):
        if a == b:
            A = J[i, S:, S:]
            assert np.array_equal(A, A.T)
            stat, _ = inertia(A)
            assert stat == [31, 114, 175]
            quotient_inertias.append({"charge": a, "inertia": stat})
    return {
        "schema": "11d-1-9-form-BF-action-cross-control-v1",
        "source_sha256": {"Euler": bound["Euler"], "fermionic_homotopy": bound["fermionic_homotopy"],
                          "action_receipt": sha(ledger)},
        "control": "one chosen spinor; polynomial action and gauge identities, not a closure witness",
        "quotient_kinetic_rank_at_timelike_and_null_samples": [20, 20],
        "polynomial_gauge_cells": noether,
        "old_fermion_degree_one_quotient_correction_rank": 10,
        "wrong_constant_source_nonzero_cells": mutation,
        "required_old_defect_quotient_inertias": quotient_inertias,
        "minimum_separate_copies_from_inertia_necessity": 12,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("euler", "homotopy", "ledger", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    z = seal(args.euler, args.homotopy, args.ledger)
    with args.output.open("x") as out:
        json.dump(z, out, sort_keys=True, indent=2)
        out.write("\n")
    print(z["old_fermion_degree_one_quotient_correction_rank"], z["polynomial_gauge_cells"])
