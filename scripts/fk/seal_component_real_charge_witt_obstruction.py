#!/usr/bin/env python3
"""Replay the finite-dimensional inputs to the real projective charge-space obstruction."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, inertia, sha


def seal(root, origin):
    inputs = {
        "Euler": root / "component_susy_euler_polynomial_v1/device.json.bin",
        "bosonic_homotopy": root / "component_boson_closure_gauge_homotopy_v1/device.json.bin",
        "six_FB_and_BF": root / "component_susy_gauge_polynomial_v1/device.json.bin",
    }
    previous = json.loads(origin.read_bytes())["sources_sha256"]
    hashes = {k: sha(v) for k, v in inputs.items()}
    assert all(previous[k] == v for k, v in hashes.items())
    q, e, b = (inputs[k] for k in ("six_FB_and_BF", "Euler", "bosonic_homotopy"))
    qo, qs = header(q, b"QGAUGEP1", "<4IQ")
    eo, es = header(e, b"EQSUSYP1", "<6IQ4i")
    bo, bs = header(b, b"BOSGAUH1", "<4IQ")
    assert qs[0] == es[0] == bs[0] == 0
    assert bs[-1] == D * len(PAIRS) * B * B

    # The archived homotopy stores t/2. At p*=e_0 its charge matrix is I_32.
    t = np.memmap(b, dtype="<i4", mode="r", offset=bo+8*len(PAIRS)*66*B,
                  shape=(D, len(PAIRS)))[0]
    assert np.array_equal(t, [int(a == b) for a, b in PAIRS])

    bf = np.memmap(q, dtype="<i4", mode="r", offset=qo, shape=(S, B, F))
    fb6 = np.memmap(q, dtype="<i4", mode="r", offset=qo+bf.nbytes, shape=(D, S, F, B))[0]
    kb = np.memmap(e, dtype="<i2", mode="r", offset=eo, shape=(66, B+1, B+1))
    es = np.memmap(e, dtype="<i2", mode="r", offset=eo+kb.nbytes, shape=(D, F, F))[0]
    kb = kb[0, :B, :B]

    # At e_0 the images of the actual gauges are exactly the following coordinate slots.
    fields = list(combinations_with_replacement(range(D), 2)) + list(combinations(range(D), 3))
    bi = [i for i, axes in enumerate(fields) if 0 not in axes]
    bg = [i for i, axes in enumerate(fields) if 0 in axes]
    fi = list(range(S, F))
    fg = list(range(S))
    assert (len(bi), len(bg), len(fi), len(fg)) == (175, 56, 320, 32)
    assert not bf[:, bi, :][:, :, fg].any()
    assert not fb6[:, fi, :][:, :, bg].any()
    assert np.array_equal(kb, kb.T) and np.array_equal(es, es.T)
    assert not kb[bg, :].any() and not es[fg, :].any()
    x = bf[:, bi, :][:, :, fi].astype(np.float64)
    y = fb6[:, fi, :][:, :, bi].astype(np.float64)
    raw_k = kb[np.ix_(bi, bi)].astype(np.int64)
    fermion = es[np.ix_(fi, fi)].astype(np.int64)
    n_m = sum(i < D*(D+1)//2 for i in bi)
    assert n_m == 55
    assert not raw_k[:n_m, n_m:].any()
    # K*=Kraw times -1/4 on the metric and -1/2 on the three-form.
    # Use 4 K* for exact integer adjoint and inertia checks.
    boson4 = -raw_k.copy()
    boson4[n_m:, :] *= 2
    kstat, _ = inertia(boson4)
    estat, eblocks = inertia(fermion)
    assert kstat == [174, 1, 0] and estat == [288, 32, 0]

    def sup(a):
        return int(np.max(np.abs(a)))
    bound = max(2*len(fi)*sup(x)*sup(y)+12,
                6*len(bi)*sup(boson4)*sup(x)+4*len(fi)*sup(y)*sup(fermion))
    assert bound < 2**53
    left = 6 * (boson4.astype(np.float64) @ x)
    right = 4 * (y.transpose(0, 2, 1) @ fermion.astype(np.float64))
    assert np.array_equal(left, right)
    target = 12 * np.eye(len(bi), dtype=np.float64)
    for a, b in PAIRS:
        residual = x[a] @ y[b] + x[b] @ y[a]
        assert np.array_equal(residual, target if a == b else np.zeros_like(target)), (a, b)
    mutation = {
        "opposite_old_adjoint_sign_nonzero_cells": int(np.count_nonzero(left+right)),
        "spurious_offdiagonal_translation_nonzero_cells": int(
            np.count_nonzero(x[0] @ y[1] + x[1] @ y[0] - target)),
    }
    assert all(mutation.values())

    # Adams, Vector Fields on Spheres, Theorem 7.4. The topological proof is in the ledger.
    phi = sum(i % 8 in (0, 1, 2, 4) for i in range(1, S))
    modulus = 2**phi
    signed_fermion = estat[0]-estat[1]
    assert (phi, modulus, signed_fermion) == (15, 32768, 256)
    return {
        "schema": "11d-real-projective-charge-Witt-obstruction-inputs-v1",
        "source_sha256": {**hashes, "quadratic_origin_homology": sha(origin)},
        "momentum": {"p_star": [1]+[0]*(D-1), "mass_shell_quotient_used": False},
        "charge_translation": {"diagonal_coefficient": 1, "off_diagonal_coefficient": 0,
                               "checked_pairs": len(PAIRS)},
        "old_bosonic_quotient": {"dimension": len(bi), "gauge_dimension": len(bg),
            "kinetic_inertia": kstat, "metric_factor": "-1/4", "three_form_factor": "-1/2"},
        "old_fermionic_quotient": {"dimension": len(fi), "gauge_dimension": len(fg),
            "kinetic_inertia": estat, "support_blocks": eblocks, "signed_rank": signed_fermion},
        "exact_integer_products": {"gauge_descent_cells": S*(len(bi)*len(fg)+len(fi)*len(bg)),
            "adjoint_cells": int(left.size), "boson_closure_cells": len(PAIRS)*len(bi)**2,
            "absolute_arithmetic_bound": bound, "negative_controls": mutation},
        "topological_input": {"source": "Adams (1962), Vector Fields on Spheres, Theorem 7.4",
            "real_projective_dimension": S-1, "phi": phi, "tautological_reduced_class_order": modulus,
            "forced_reduced_Witt_class_coefficient": -signed_fermion,
            "forced_reduced_Witt_class_order": modulus//signed_fermion},
        "artifact_role": "literal finite-dimensional input replay for separate mathematical proof",
        "independent_frozen_F_K_claim": False,
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("root", "origin", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = seal(args.root, args.origin)
    with args.output.open("x") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(json.dumps(result["exact_integer_products"], sort_keys=True))
