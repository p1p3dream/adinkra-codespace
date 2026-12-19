#!/usr/bin/env python3
"""Rebuild the immutable literal A3 Cartan operator at the pinned null anchor."""

import argparse
from itertools import combinations
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_recoupled_metric import ANCHOR
from run_frozen_flat_top_leading import load, put, sh
from solve_frozen_Maxwell_global_metric_bands import exact_metric_setup
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices


def gaussian(A, dtype):
    z = np.stack((A.real, A.imag), axis=-1)
    assert np.array_equal(z, z.round())
    limits = np.iinfo(np.dtype(dtype))
    assert z.min() >= limits.min and z.max() <= limits.max
    return z.astype(dtype)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("metric", type=Path)
    p.add_argument("plan", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    D = {"Clifford": load(a.fixture), "literal_metric": load(a.metric)}
    cl = D["Clifford"]
    _, _, _, _, S, V, H = action_basis(cl)
    _, _, _, B = exact_metric_setup(D)
    brackets = (B[7]+1j*B[8])/2
    assert not brackets.real.any()
    Si = S.conj().T/np.sum(np.abs(S)**2, axis=0).round()[:, None]
    div = lcm(*(z.as_integer_ratio()[1] for x in Si.flat for z in (x.real, x.imag)))
    gam = cl["gamma_columns"]
    c = [(i, -z) for i, z in cl["C_inverse_columns"]]
    ch = np.zeros((32, 32), dtype=np.int32)
    for j, (i, z) in enumerate(c):
        ch[i, j] = z
    raw_q = 1j*(ch @ (gamma_matrices(cl)[7]+1j*gamma_matrices(cl)[8]))
    G = np.empty((2048, 32), dtype="<i2")
    for mask in range(2048):
        for j, (i, v) in enumerate(c):
            for k in reversed(range(11)):
                if mask >> k & 1:
                    i, z = gam[k][i]
                    v *= z * (-1 if k == 0 else 1)
            G[mask, j] = v*(i+1)
    dual = np.zeros((320, 4), dtype="<i2")
    for v in range(1, 11):
        for s in range(32):
            j, x = gam[v][s]
            k, y = gam[0][j]
            t, f = c[s]
            u, b = c[k]
            dual[(v-1)*32+s] = v, t, f, u+32*int(-x*y*b < 0)
    assert np.array_equal(S @ (Si*div), div*np.eye(32))
    assert gaussian(brackets, "<i4").shape == gaussian(raw_q, "<i2").shape == (32, 32, 2)
    assert len(a.plan.read_bytes()) == 12+28*45705
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out/"stage.npz", S_inv=gaussian(Si*div, "<i4"), S=gaussian(S, "<i4"),
                        H=gaussian(H[1:].reshape(320, 320), "<i4"), B=gaussian(brackets, "<i4"),
                        p=gaussian(ANCHOR, "<i4"), div=div)
    G.tofile(a.out/"gamma.i16")
    dual.tofile(a.out/"h-dual.i16")
    gaussian(raw_q, "<i2").tofile(a.out/"raw-twoB.i16")
    put(a.out/"literal-bank-inputs.json", {"schema": "11d-frozen-A3-portable-literal-bank-v1",
        "plan_sha256": sh(a.plan), "fixture_sha256": sh(a.fixture), "metric_sha256": sh(a.metric),
        "source_cartesian_to_Cartan_denominator": div,
        "inputs": {f: sh(a.out/f) for f in ("stage.npz", "gamma.i16", "h-dual.i16", "raw-twoB.i16")}})
    print("Rebuilt the literal Cartesian and Cartan operand inputs at the pinned nonzero null direction.")


if __name__ == "__main__":
    main()
