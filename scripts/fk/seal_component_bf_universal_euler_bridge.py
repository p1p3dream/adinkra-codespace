#!/usr/bin/env python3
"""Check the factorized all-charge 1/9 BF OO witness and expose mixed failures."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha


def seal(root, action):
    previous = json.loads(action.read_bytes())["inputs_sha256"]
    inputs = {
        "Euler": root/"component_susy_euler_polynomial_v1/device.json.bin",
        "fermionic_homotopy": root/"component_fermion_closure_euler_homotopy_v1/device.json.bin",
        "bosonic_homotopy": root/"component_boson_closure_gauge_homotopy_v1/device.json.bin",
        "six_FB_and_BF": root/"component_susy_gauge_polynomial_v1/device.json.bin",
    }
    assert {k: sha(v) for k, v in inputs.items()} == previous
    ep, fp, bp, qp = inputs.values()
    ei, _ = header(ep, b"EQSUSYP1", "<6IQ4i")
    fi, _ = header(fp, b"FERMEUH1", "<6I2Q")
    bi, _ = header(bp, b"BOSGAUH1", "<4IQ")
    qi, _ = header(qp, b"QGAUGEP1", "<4IQ")
    E = np.memmap(ep, dtype="<i2", mode="r", offset=ei+2*66*(B+1)**2,
                  shape=(D, F, F)).astype(np.int64)
    J = np.memmap(fp, dtype="<i2", mode="r", offset=fi+2*D*F*F, shape=(len(PAIRS), F, F))
    H = np.memmap(fp, dtype="<i4", mode="r", offset=fi+2*D*F*F+J.nbytes,
                  shape=(len(PAIRS), S, F))
    BF = np.memmap(qp, dtype="<i4", mode="r", offset=qi, shape=(S, B, F))
    FB6 = np.memmap(qp, dtype="<i4", mode="r", offset=qi+BF.nbytes, shape=(D, S, F, B))
    t = np.memmap(bp, dtype="<i4", mode="r", offset=bi+8*len(PAIRS)*66*B, shape=(D, len(PAIRS)))

    # W-coordinate block q=a is selected by P_a. Compare the first action identity
    # for M_C in that block exactly, keeping all old spinor and input indices.
    pairs = list(combinations(range(D), 2))
    W = -E.reshape(D, D, S, F)
    Z = np.stack([W[i, j] for i, j in pairs])
    contracted = np.zeros_like(W)
    for k, (i, j) in enumerate(pairs):
        contracted[i, j] = Z[k]
        contracted[j, i] = -Z[k]
    assert np.array_equal(contracted, W)
    gauges = np.eye(F, dtype=np.int64).reshape(F, D, S).transpose(1, 0, 2)
    gauge_cells = 0
    for i in range(D):
        for j in range(i, D):
            v = E[i] @ gauges[j]
            if i != j:
                v += E[j] @ gauges[i]
            assert not v.any()
            gauge_cells += v.size

    # Virtual T_b^T: at charge-slot a its numerator is J9_ab, denominator 216.
    # The four independently addressed mixed-return paths are checked before
    # composing with E. No full carrier-sized matrix is built.
    idx = {pair: k for k, pair in enumerate(PAIRS)}

    def block(outer_charge, selected_charge):
        return J[idx[tuple(sorted((selected_charge, outer_charge)))]].astype(np.int32)

    gram_cells = 0
    for k, (a, b) in enumerate(PAIRS):
        lhs = block(b, a) + block(a, b).T + block(a, b) + block(b, a).T
        assert np.array_equal(lhs, 4*J[k].astype(np.int32)), (a, b)
        gram_cells += lhs.size

    # BOSGAUH1 stores kappa=t_physical/2, and FB6 is six times FB.
    # Include both diagonal and off-diagonal nonzero translations as controls.
    closure = []
    for a, b in [(0, 0), (0, 16), (0, 17)]:
        k = idx[a, b]
        baseline = (FB6[:, a].astype(np.float64) @ BF[b].astype(np.float64)
                    + FB6[:, b].astype(np.float64) @ BF[a].astype(np.float64))
        transfer = t[:, k, None, None]*np.eye(F, dtype=np.int64)
        assert (B*2*int(np.max(np.abs(FB6[:, [a, b]])))*int(np.max(np.abs(BF[[a, b]])))
                +12*int(np.max(np.abs(t[:, k])))) < 2**53
        assert 352*int(np.max(np.abs(J[k])))*int(np.max(np.abs(E))) < 2**53
        base = 9*(baseline-12*transfer).astype(np.int64)
        euler = J[k].astype(np.float64) @ E.astype(np.float64)
        h = gauges @ H[k].astype(np.int64)
        assert not (base-euler-h).any()
        wrong_sign_cells = int(np.count_nonzero(base+euler-h))
        half_translation_cells = int(np.count_nonzero(base+54*transfer-euler-h))
        assert wrong_sign_cells
        assert half_translation_cells == {(0, 0): 704, (0, 16): 0, (0, 17): 352}[a, b]
        closure.append({"charges": [a, b], "cells": base.size,
                        "wrong_Euler_sign_nonzero_cells": wrong_sign_cells,
                        "half_translation_nonzero_cells": half_translation_cells})

    # At p=0 all ordinary and BF gauges vanish. In input carrier slot b, P_a
    # vanishes and P_b is the identity on the vector-spinor coordinates.
    a, b = 0, 16
    out, field = map(int, np.argwhere(BF[a])[0])
    oa = int(BF[a, out, field])
    assert oa
    zi, zs, infield = map(int, np.argwhere(Z)[0])
    aa = int(Z[zi, zs, infield])
    assert aa
    # From input in slot b to output in slot a, Z_a P_b has this entry;
    # Z_b P_a vanishes on that input.
    assert a != b
    return {
        "schema": "11d-universal-carrier-BF-full-OO-only-witness-v1",
        "source_sha256": {**previous, "base_action_receipt": sha(action)},
        "declared_new_raw_fields": {"one_forms": D*S*S, "nine_forms": len(pairs)*S*S},
        "declared_new_generic_quotient": {"bosons": 2*(D-1)*S*S, "fermions": 0},
        "charge_pairs": len(PAIRS),
        "exact_pre_E_gram_cells": gram_cells,
        "exact_universal_Z_cells": int(contracted.size),
        "exact_old_fermion_Noether_cells": gauge_cells,
        "literal_old_block_replay": closure,
        "failure_at_origin": {
            "OA_even": {"charges": [a, b], "input_carrier_charge": b,
                        "input_vector_spinor_index": field, "old_boson_output": out, "entry": oa},
            "AA_even": {"charges": [a, b], "input_carrier_charge": b,
                        "input_vector_spinor_index": infield, "output_carrier_charge": a,
                        "output_dual_bivector": list(pairs[zi]), "output_carrier_spinor": zs, "entry": aa},
        },
        "scope": "old-old Euler cancellation modulo actual gauges; not full action-closing supersymmetry",
    }


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for name in ("root", "action", "output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    z = seal(a.root, a.action)
    with a.output.open("x") as out:
        json.dump(z, out, indent=2, sort_keys=True)
        out.write("\n")
    print(z["exact_pre_E_gram_cells"], z["literal_old_block_replay"], z["failure_at_origin"])
