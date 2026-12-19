"""Exclude the finite mixed-response atlas by a shared affine probe lift."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s

P, I0, U0, V0 = 1049, 426, 16, 770


def mod(z):
    def rat(a):
        return int(a.p) * pow(int(a.q), -1, P) % P
    a, b = z.as_real_imag()
    return (rat(a) + I0 * rat(b)) % P


def mat(M):
    return np.array([[mod(z) for z in row] for row in M.tolist()], dtype=np.int64)


def polyval(values):
    v = 0
    for a in values:
        v = (v * U0 + mod(s.sympify(a))) % P
    return v


def rref(A):
    A = A.copy() % P
    pivots = []
    for j in range(A.shape[1]):
        r = len(pivots)
        nz = np.flatnonzero(A[r:, j])
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        A[[r, i], :] = A[[i, r], :]
        A[r, :] = A[r, :] * pow(int(A[r, j]), -1, P) % P
        col = A[:, j].copy()
        col[r] = 0
        A = (A - col[:, None] * A[r:r + 1, :]) % P
        pivots.append(j)
        if len(pivots) == A.shape[0]:
            break
    return A, pivots


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    assert s.isprime(P) and I0**2 % P == P - 1
    al, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json",
                  "b39e8981937e351ea1f86ed6ec27b0639bd476a242dc7fb7b34aef997de07acc")
    atlas, th = read("p05_doublet_carrier_rank4_aligned_outer_two_mixed-20261202.json",
                     "86d1d68f012d0aae939ff526b7262423ac5932f6cfbcf12ee42bbca2f6787362")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", al["graph_atlas_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", al["cross_arrays_sha256"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    src, _, _, refs = bind()
    data = []
    for i, (d, child) in enumerate(zip(src, raw["individual"])):
        B0 = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        B = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * B0).to_Matrix()
             for K in d["K"]]
        graph_join = G * mf(16, 6, child["mismatch_adjoint_join"]).to_Matrix()
        for j, off in enumerate((2 * i, 4, 12 + 2 * i)):
            wanted = s.zeros(16, 2)
            wanted[off:off + 2, :] = mu if i == 1 and j == 1 else s.eye(2)
            assert graph_join[:, 2 * j:2 * j + 2] == wanted
        J = mf(14, 6, child["chiral_free_probes"])
        iz = [(mf(3, 14, x) * J).to_Matrix() for x in child["visible_invisible_factor_coefficients"]]
        iz = [iz[0][h, :].col_join(iz[1][h, :]) / a for h, a in enumerate((4, 2, 4))]
        assert iz[1][:, :2] == s.I / 2 * s.eye(2) and iz[1][:, 2:].is_zero_matrix
        assert B[1][4:12, 2:].is_zero_matrix
        assert all(B[h][4:12, :2].is_zero_matrix and iz[h][:, :2].is_zero_matrix for h in (0, 2))
        D = [iz[1][:, :2].inv() * iz[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h, a in zip((0, 2), D)]
        data.append((B, H, D))
    assert data[0][1][0][6:12, :] == data[1][1][1][6:12, :]
    assert data[0][1][1][6:12, :] == data[1][1][0][6:12, :]

    u, v = s.symbols("u v")
    parse = lambda z: s.Poly.from_list(list(map(s.sympify, z)), u, domain=s.QQ_I).as_expr()
    quartic = parse(atlas["quartic"])
    assert atlas["quartic"] == al["common_quartic"] and polyval(atlas["quartic"]) == 0
    assert s.Poly(quartic, u, domain=s.QQ_I).is_irreducible
    gl = np.array([1, U0], dtype=np.int64)
    gr = gl @ mat(mu) % P
    F = np.zeros((4, 16), dtype=np.int64)
    for r, (j, g0) in enumerate(zip((0, 2, 12, 14), (gl, gr, gl, gr))):
        F[r, j:j + 2] = g0
    mid = np.zeros((1, 16), dtype=np.int64)
    mid[0, 4:6] = gl

    cases = []
    for c in atlas["cases"]:
        coeff = c["TN_line_binary_coefficients"]
        q0 = sum(parse(e) * v**k for k, e in enumerate(coeff))
        norm = s.Poly(s.resultant(quartic, q0, u), v, domain=s.QQ_I).monic()
        assert norm.degree() == 8 and norm.is_irreducible
        assert polyval(coeff[2]) != 0 and sum(polyval(a) * V0**k for k, a in enumerate(coeff)) % P == 0
        Eamp = np.array([[polyval(a) for a in row] for row in c["pinned_outer_plane"]], dtype=np.int64)
        TN = np.array([[polyval(a) for a in row] for row in c["TN_plane"]], dtype=np.int64)
        q = (TN[0, :] + V0 * TN[1, :]) % P
        assert np.any(q)
        E = Eamp @ F % P
        E3 = np.vstack([E, mid])
        L = np.zeros((48, 47), dtype=np.int64)
        choices = []
        for i, (B0, H0, D0) in enumerate(data):
            B, H, D = list(map(mat, B0)), list(map(mat, H0)), list(map(mat, D0))
            ro = E @ B[1][:, 2:] % P
            qo = np.stack([q @ H[h][6:12, :] % P for h in range(2)])
            assert len(rref(qo)[1]) == 1
            jh = next(j for j in range(2) if np.any(qo[j]))
            h = qo[jh, :]
            jr = next(j for j, row in enumerate(ro) if len(rref(np.vstack([h, row]))[1]) == 2)
            R = np.vstack([h, ro[jr]])
            rc = rref(R)[1]
            Rinv, p0 = rref(np.hstack([R[:, rc].T, np.eye(2, dtype=np.int64)]))
            assert p0 == [0, 1]
            coords = ro[:, rc] @ Rinv[:, 2:].T % P
            assert np.all((coords @ R - ro) % P == 0)

            W = np.vstack([np.column_stack([Eamp[:, 2 * a + i], E @ B[h][:, :2] % P])
                           for a, h in enumerate((0, 2))])
            assert len(rref(W)[1]) == 2
            jb = next(j for j in range(len(W)) if W[j, 0])
            beta = W[jb, 1:] * pow(int(W[jb, 0]), -1, P) % P
            M = (W[:, 1:] - W[:, 0, None] * beta) % P
            jv = next(j for j in range(len(M)) if np.any(M[j]))
            line = M[jv, :]
            choices.append(dict(side=i, TN_outer_row=jh, opposite_probe_row=jr,
                                outer_probe_columns=rc, graph_normalization_row=jb, pure_middle_row=jv))
            for r in range(3):
                for a in range(2):
                    start = 24 * i + 8 * r + 4 * a
                    block = L[start:start + 4, :]
                    block[:, 6 * r:6 * r + 6] = H[a][6:12, :].T
                    # m_middle = beta*alpha + v_i*(eta_i*alpha + c_i*b_middle).
                    block[:, 18 + 2 * i] = (line @ D[a]) * int(r == 2)
                    block[:, 19 + 2 * i] = (line @ D[a]) * int(coords[r, 1] if r < 2 else 0)
                    z = 22 + 12 * i + 4 * r + 2 * a
                    block[:, z:z + 2] = -R.T
                    block[:, -1] = -E3[r, :] @ H[a] - int(r == 2) * (beta @ D[a])
        L %= P
        assert len(rref(L[:, :46])[1]) == 43
        cols = rref(L)[1]
        assert len(cols) == 44 and cols[-1] == 46
        rows = rref(L[:, cols].T)[1]
        minor = L[np.ix_(rows, cols)]
        determinant = int(DomainMatrix.from_Matrix(s.Matrix(minor.tolist())).convert_to(s.GF(P)).det()) % P
        assert determinant != 0
        nc = json.dumps(list(map(str, norm.all_coeffs())), separators=(",", ":")).encode()
        cases.append(dict(rank_one_side=c["rank_one_side"], norm_sha256=sha256(nc).hexdigest(),
                          norm_irreducible_degree=8, shape=[48, 46],
                          lift_coefficient_rank_upper_bound=43, augmented_lower_bound=44,
                          minor_rows=rows, minor_columns=cols, minor_mod_prime=determinant,
                          nonzero_chart_choices=choices))
    receipt = dict(schema="p05-full-visible-rank-four-aligned-outer-two-mixed-lift-excluded-v1",
                   finite_mixed_atlas_sha256=th, aligned_sha256=ah, coframe_sha256=gh,
                   literal_cross_sha256=rh, source=refs, split_prime=P, i_image=I0,
                   graph_image=U0, TN_parameter_image=V0, cases=cases,
                   scope="all mixed response ranks (1,2)/(2,1) at nonzero aligned middle with outer projection rank two, fixed c=0 and full visible total rank four")
    raw = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(raw)
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
