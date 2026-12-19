#!/usr/bin/env python3
"""Six-cell exact rejection of the covariant 1/9 BF two-form carrier."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "offshell11"))
from count_p04_invariant_channels import convolve, exterior, invariant_dimension

ROWS = [(0, 3, 97, 98), (0, 5, 77, 105), (0, 11, 100, 320),
        (0, 12, 264, 194), (0, 14, 290, 62), (0, 17, 68, 116)]


def seal(root, action):
    bound = json.loads(action.read_bytes())["inputs_sha256"]
    manifest = json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    basis = manifest["formats"]["H1760MJ1"]
    physical = root/basis["path"]
    raw = physical.read_bytes()
    assert len(raw) == basis["expected_bytes"] and sha(physical) == basis["sha256"]
    archive = root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    qsrc = root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(archive) == bound["fermionic_homotopy"] and sha(qsrc) == bound["six_FB_and_BF"]
    fo, _ = header(archive, b"FERMEUH1", "<6I2Q")
    qo, _ = header(qsrc, b"QGAUGEP1", "<4IQ")
    J = np.memmap(archive, dtype="<i2", mode="r", offset=fo+2*D*F*F,
                  shape=(len(PAIRS), F, F))
    FB6 = np.memmap(qsrc, dtype="<i4", mode="r", offset=qo+4*S*B*F, shape=(D, S, F, B))
    gamma = np.frombuffer(raw, dtype="<i1", offset=8+2*1024*8, count=11*S*S)
    gamma = gamma.reshape(D, S, S).astype(np.int64)
    # Archive's primal parameter: the old metric arrow uses gamma word on e_a.
    assert np.array_equal(FB6[0, :, S:2*S, D].T, -3*(gamma[0] @ gamma[1]))
    eta = np.array([-1]+[1]*(D-1))
    g = eta[:, None, None] * gamma
    ext = list(combinations(range(D), 2))
    identity = np.eye(S, dtype=np.int64)
    zero = np.zeros_like(identity)

    def biv(i, j):
        return g[i] @ g[j] if i != j else zero

    P = np.stack([biv(i, j) for i, j in ext])
    assert np.all(np.sum(np.abs(P), axis=1) == 1)
    photos = [set(np.nonzero(P[:, :, a])[1]) for a in range(S)]
    assert {len(p) for p in photos} == {25}
    conditional_cells = 0
    for k, (a, b) in enumerate(PAIRS):
        missing = sorted(set(range(S))-photos[a]-photos[b])
        coords = [S*v+s for v in range(1, D) for s in missing]
        test = J[k][np.ix_(coords, coords)]
        assert not test.any()
        conditional_cells += test.size

    # Independent B5 dimension upper bounds for the actual equivariant T and Phi.
    ext_chars = [exterior(k) for k in range(6)]
    tleft = convolve(convolve(ext_chars[1], ext_chars[1]), ext_chars[2])
    t_counts = [invariant_dimension(convolve(tleft, q)) for q in ext_chars]
    p_counts = [invariant_dimension(convolve(ext_chars[2], q)) for q in ext_chars]
    assert t_counts == [1, 0, 3, 0, 1, 0] and p_counts == [0, 0, 1, 0, 0, 0]

    cache = {}

    def t_basis(u, v):
        if (u, v) not in cache:
            values = []
            for m, n in ext:
                w = eta[m]*eta[n]  # raise the canonical dual carrier index.
                fourth = g[u] @ g[v] @ g[m] @ g[n] if len({u, v, m, n}) == 4 else zero
                values.append([
                    w*(eta[u]*int(u == v))*biv(m, n),
                    w*(eta[m]*int(v == m)*biv(u, n)-eta[n]*int(v == n)*biv(u, m)),
                    w*(eta[m]*int(u == m)*biv(v, n)-eta[n]*int(u == n)*biv(v, m)),
                    (int(u == m and v == n)-int(u == n and v == m))*identity,
                    w*fourth,
                ])
            cache[u, v] = np.stack(values, axis=1)
        return cache[u, v]

    matrix, rhs = [], []
    for a, b, i, j in ROWS:
        u, r = divmod(i, S)
        v, s = divmod(j, S)
        assert u and v  # actual old quotient at e0.
        forward, reverse = t_basis(v, u), t_basis(u, v)
        matrix.append((forward[:, :, s, b] @ P[:, r, a] + forward[:, :, s, a] @ P[:, r, b]
                     + reverse[:, :, r, a] @ P[:, s, b] + reverse[:, :, r, b] @ P[:, s, a]).tolist())
        rhs.append(int(J[PAIRS.index((a, b)), i, j]))
    design = Matrix(matrix)
    first_minor = int(design[:5, :].det())
    augmented = design.row_join(Matrix(rhs))
    determinant = int(augmented.det())
    assert first_minor and determinant
    dual = Matrix([[0, 2, 0, -2, -2, 3]])
    dual_target = int((dual*Matrix(rhs))[0])
    assert dual*design == Matrix([[0]*5]) and dual_target == -36
    n = augmented.T.nullspace()  # full augmented map must have zero nullity.
    assert not n
    return {
        "schema": "11d-lambda2-carrier-1-9-BF-equivariant-degree-one-obstruction-v1",
        "source_sha256": {"gamma": basis["sha256"], "J9": bound["fermionic_homotopy"],
                          "FB6": bound["six_FB_and_BF"], "base_action_receipt": sha(action)},
        "primal_charge_chart_metric_FB6_entries_checked": S*S,
        "evaluated_Phi_rank_all_32_coordinate_charges": 25,
        "necessary_kernel_restriction_cells": conditional_cells,
        "constant_Phi_multiplicities_by_Clifford_grade": p_counts,
        "T_multiplicities_by_Clifford_grade": t_counts,
        "rows_charge_a_b_old_F_row_col": ROWS,
        "design": matrix,
        "target_J9_numerators": rhs,
        "first_minor": first_minor,
        "augmented_determinant": determinant,
        "four_cell_left_annihilator": [int(x) for x in dual],
        "four_cell_target_pairing": dual_target,
        "design_rank": 5,
        "augmented_rank": 6,
        "claim": "fixed old arrows, separate 1/9-BF gauge/kinetics, Lorentz-equivariant polynomial completion",
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("root", "action", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    z = seal(args.root, args.action)
    with args.output.open("x") as out:
        json.dump(z, out, sort_keys=True, indent=2)
        out.write("\n")
    print(z["constant_Phi_multiplicities_by_Clifford_grade"], z["T_multiplicities_by_Clifford_grade"],
          z["first_minor"], z["augmented_determinant"], z["necessary_kernel_restriction_cells"])
