"""Bound the singular non-reversal slot-split probe atlas by a projective resultant."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_two_mixed_lift_no import I0, P, U0, mat, polyval, rref
from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def det(A):
    d = DomainMatrix.from_Matrix(s.Matrix(A.tolist())).convert_to(s.GF(P)).det()
    return int(d) % P


def interpolate(values):
    n = len(values)
    V = np.array([[pow(i, j, P) for j in range(n)] + [int(values[i])] for i in range(n)],
                 dtype=np.int64)
    reduced, pivots = rref(V)
    assert pivots == list(range(n))
    return reduced[:, -1]


def build_probe_forms():
    """Bind the two necessary homogeneous probe forms at the certified split prime."""
    atlas, ah = read("p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.json",
                     "44ec8512a649636b909678f511936d7072047c379896902043b9353fe6cf3d0c")
    al, bh = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json", atlas["aligned_sha256"])
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", atlas["coframe_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", atlas["literal_cross_sha256"])
    u = s.symbols("u")
    quartic = s.Poly.from_list(list(map(s.sympify, al["common_quartic"])), u, domain=s.QQ_I)
    assert quartic.degree() == 4 and quartic.is_irreducible
    assert s.isprime(P) and I0**2 % P == P - 1 and polyval(al["common_quartic"]) == 0

    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mat(mf(2, 2, g["right_middle_change"]).to_Matrix())
    src, _, _, refs = bind()
    data, universal = [], []
    for d, ch in zip(src, raw["individual"]):
        B0 = mf(16, 6, ch["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        B = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * B0).to_Matrix()
             for K in d["K"]]
        J = mf(14, 6, ch["chiral_free_probes"])
        iz = [(mf(3, 14, a) * J).to_Matrix() for a in ch["visible_invisible_factor_coefficients"]]
        iz = [iz[0][h, :].col_join(iz[1][h, :]) / weight for h, weight in enumerate((4, 2, 4))]
        assert iz[1][:, :2] == s.I / 2 * s.eye(2) and iz[1][:, 2:].is_zero_matrix
        assert B[1][4:12, 2:].is_zero_matrix
        assert all(B[h][4:12, :2].is_zero_matrix and iz[h][:, :2].is_zero_matrix for h in (0, 2))
        D = [iz[1][:, :2].inv() * iz[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h, a in zip((0, 2), D)]
        universal.append(H)
        data.append(tuple(list(map(mat, x)) for x in (B, H, D)))
    A, B = [H[6:12, :] for H in universal[0]]
    assert A == universal[1][1][6:12, :] and B == universal[1][0][6:12, :]
    T = A.row_join(B)
    assert T.rank() == 6
    N0 = s.Matrix.hstack(*T.nullspace())
    assert (N0[:4, :].row_join(N0[4:, :])).det() != 0
    N = mat(N0)
    assert len(rref(N)[1]) == 2

    gl = np.array([1, U0], dtype=np.int64)
    gr = gl @ mu % P
    F = np.zeros((4, 16), dtype=np.int64)
    for j, start, line in zip(range(4), (0, 2, 12, 14), (gl, gr, gl, gr)):
        F[j, start:start + 2] = line
    middle = np.zeros(16, dtype=np.int64)
    middle[4:6] = gl
    k = np.array([polyval(z) for z in al["cases"][0]["left_kernel"]], dtype=np.int64)
    M = F @ data[0][0][1][:, 2:] % P
    assert len(rref(M)[1]) == 3 and not np.any(k @ M % P)

    def tn_form(a, b, c, d):
        z0, z1 = k[0] * c - k[1] * d, k[2] * a - k[3] * b
        h = np.array([a * z0, b * z0, c * z1, d * z1], dtype=np.int64) @ M % P
        return det(np.stack([h @ N[:4, :], h @ N[4:, :]]) % P)

    columns = list(range(1, 19))  # remove the first TN lift column; retain affine RHS

    def lift_form(a, b, c, d):
        amplitudes = np.array([[a, b, 0, 0], [0, 0, c, d]], dtype=np.int64)
        E = amplitudes @ F % P
        L = np.zeros((18, 19), dtype=np.int64)
        for i, (base, H, D) in enumerate(data):
            R = E @ base[1][:, 2:] % P
            Gp = np.array([[amplitudes[0, i], *(E[0, :] @ base[0][:, :2] % P)],
                           [amplitudes[1, 2 + i], *(E[1, :] @ base[2][:, :2] % P)]], dtype=np.int64)
            n = np.cross(Gp[0, :], Gp[1, :]) % P
            L[16 + i, 6 + 2 * i:8 + 2 * i] = n[1:]
            L[16 + i, 18] = -n[0]
            for j in range(2):
                X = L[8 * i + 4 * j:8 * i + 4 * j + 4, :]
                X[:, :6] = H[j][6:12, :].T
                X[:, 6 + 2 * i:8 + 2 * i] = D[j].T
                X[:, 10 + 4 * i + 2 * j:12 + 4 * i + 2 * j] = -R.T
                X[:, 18] = -middle @ H[j]
        return det(L[:, columns] % P)

    reciprocal_basis = np.array([[1, 1, 0, 0], [0, 0, 1, 1]], dtype=np.int64)
    reciprocal_response_rank = len(rref(reciprocal_basis @ M % P)[1])
    assert reciprocal_response_rank == 2
    kernel_slot_delta = int((k[0] * k[2] - k[1] * k[3]) % P)
    return tn_form, lift_form, (ah, bh, gh, rh, refs, columns,
                                reciprocal_response_rank, kernel_slot_delta)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    tn_form, lift_form, (ah, bh, gh, rh, refs, columns, _, _) = build_probe_forms()
    # Interpolate the three last-slot coefficients of the bidegree-(2,2)
    # TN form in the first slot and certify they have no common projective root.
    sample_q = np.array([interpolate([tn_form(1, b, 1, d) for d in range(3)])
                         for b in range(3)])
    coeff = [interpolate(sample_q[:, j]) for j in range(3)]
    assert [int(v[2]) for v in coeff] == list(map(int, interpolate([tn_form(0, 1, 1, d)
                                                                    for d in range(3)])))
    span = np.array([v for p in coeff for v in (list(p) + [0], [0] + list(p))], dtype=np.int64)
    assert len(rref(span)[1]) == 4
    rowset = rref(span.T)[1]
    span_minor = det(span[rowset, :])
    assert span_minor != 0

    # One first-slot specialization suffices to certify a nonzero homogeneous
    # resultant over the quartic field. Both infinity leading values are checked.
    q = interpolate([tn_form(1, 1, 1, d) for d in range(3)])
    D = interpolate([lift_form(1, 1, 1, d) for d in range(7)])
    assert q[-1] == tn_form(1, 1, 0, 1) != 0
    assert D[-1] == lift_form(1, 1, 0, 1) != 0
    syl = np.zeros((8, 8), dtype=np.int64)
    for j in range(6):
        syl[j, j:j + 3] = q
    for j in range(2):
        syl[6 + j, j:j + 7] = D
    resultant = det(syl)
    assert resultant != 0

    receipt = dict(schema="p05-full-visible-four-aligned-singular-non-reversal-finite-v1",
                   slot_split_atlas_sha256=ah, aligned_sha256=bh, coframe_sha256=gh,
                   literal_cross_sha256=rh, source=refs, split_prime=P, i_image=I0, graph_image=U0,
                   TN_bidegree=[2, 2], lift_obstruction_bidegree=[6, 6],
                   TN_last_slot_coefficients_mod_prime=[list(map(int, v)) for v in coeff],
                   first_slot_span_rows=rowset, first_slot_span_minor_mod_prime=span_minor,
                   lift_augmented_minor_columns=columns,
                   first_slot_resultant_specialization=[1, 1],
                   specialized_TN_coefficients=list(map(int, q)),
                   specialized_lift_coefficients=list(map(int, D)),
                   homogeneous_resultant_mod_prime=resultant, first_slot_polynomial_degree=24,
                   max_first_slot_points_per_graph_root=24, max_pair_points_per_graph_root=48,
                   scope="finite necessary probe atlas for non-reversal E at the singular aligned graph quartic only")
    data = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
