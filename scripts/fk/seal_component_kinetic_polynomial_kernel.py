#!/usr/bin/env python3
"""Verify the literal coefficient inputs to polynomial kinetic-kernel saturation."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B, D, F, S, header, sha
from seal_frozen_opposite_pair_membership import elimination


def gauge_residual(kinetic, kinetic_monomials, gauge):
    pairs = list(combinations_with_replacement(range(D), len(kinetic_monomials[0]) + 1))
    index = {monomial: k for k, monomial in enumerate(pairs)}
    residual = np.zeros((len(pairs), kinetic.shape[1], gauge.shape[2]), dtype=np.int64)
    gauge_entries = [list(zip(*np.nonzero(column))) for column in gauge]
    for k, monomial in enumerate(kinetic_monomials):
        for r, entries in enumerate(gauge_entries):
            row = residual[index[tuple(sorted((*monomial, r)))]]
            for i, j in entries:
                row[:, j] += kinetic[k, :, i] * gauge[r, i, j]
    return residual


def seal(source, prior):
    digest = sha(source)
    p = json.loads(prior.read_bytes())
    assert p["source_sha256"]["Euler"] == digest
    offset, stats = header(source, b"EQSUSYP1", "<6IQ4i")
    assert stats[0] == 0
    sym = list(combinations_with_replacement(range(D), 2))
    ext2 = list(combinations(range(D), 2))
    ext3 = list(combinations(range(D), 3))
    raw = np.memmap(source, dtype="<i2", mode="r", offset=offset, shape=(len(sym), B+1, B+1))
    k = raw[:, :B, :B]
    e = np.memmap(source, dtype="<i2", mode="r", offset=offset+raw.nbytes, shape=(D, F, F))
    gb = np.zeros((D, B, D+len(ext2)), dtype=np.int64)
    for w, (i, j) in enumerate(sym):
        gb[i, w, j] += 1
        gb[j, w, i] += 1
    for w, triple in enumerate(ext3, len(sym)):
        for j, axis in enumerate(triple):
            param = D+ext2.index(triple[:j]+triple[j+1:])
            gb[axis, w, param] += (-1)**j
    gf = np.eye(F, dtype=np.int64).reshape(F, D, S).transpose(1, 0, 2)
    b_res = gauge_residual(k, sym, gb)
    f_res = gauge_residual(e, [(i,) for i in range(D)], gf)
    assert not b_res.any() and not f_res.any()
    bcoords = [i for i, axes in enumerate(sym+ext3) if 0 not in axes]
    b_gauge = [i for i, axes in enumerate(sym+ext3) if 0 in axes]
    fcoords = list(range(S, F))
    assert not gb[0, bcoords, :].any() and not gf[0, fcoords, :].any()
    assert len(elimination(gb[0, b_gauge, :] % 257, 257)[1]) == len(b_gauge) == 56
    bc = k[0][np.ix_(bcoords, bcoords)].astype(np.int64)
    fc = e[0][np.ix_(fcoords, fcoords)].astype(np.int64)
    assert len(elimination(bc % 257, 257)[1]) == len(bcoords) == 175
    assert len(elimination(fc % 257, 257)[1]) == len(fcoords) == 320
    # Reverse the middle wedge sign at p_1 in A_(0,1,2).
    gb[1, len(sym), D+ext2.index((0, 2))] *= -1
    mutation = int(np.count_nonzero(gauge_residual(k, sym, gb)))
    assert mutation
    return {
        "schema": "11d-component-kinetic-polynomial-gauge-kernel-inputs-v1",
        "source_sha256": {"Euler": digest, "real_projective_witt_inputs": sha(prior)},
        "ring": "R[p0,...,p10], no shell quotient",
        "checked_polynomial_gauge_cells": {"boson": int(b_res.size), "fermion": int(f_res.size)},
        "e0_quotient_rank_minor_prime": 257,
        "e0_quotient_kinetic_ranks": {"boson": 175, "fermion": 320},
        "e0_actual_gauge_ranks": {"boson": 56, "fermion": 32},
        "wrong_exterior_gauge_sign_nonzero_cells": mutation,
        "artifact_role": "input replay only; polynomial gauge saturation is proved separately",
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("source", "prior", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    z = seal(args.source, args.prior)
    with args.output.open("x") as out:
        json.dump(z, out, indent=2, sort_keys=True)
        out.write("\n")
    print(z["checked_polynomial_gauge_cells"], z["wrong_exterior_gauge_sign_nonzero_cells"])
