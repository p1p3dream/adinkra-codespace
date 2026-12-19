"""Exact generic shared-core obstruction in the four pure-outer probe cases."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s

P, I = 1009, 469
LIFT = [1, 1, 1, 1]


def scalar(x, i0):
    a, b = x.as_real_imag()
    rat = lambda q: int(q.p) * pow(int(q.q), -1, P) % P
    return (rat(a) + i0 * rat(b)) % P


def mat(M, i0):
    return np.array([[scalar(x, i0) for x in row] for row in M.tolist()], dtype=np.int64)


def poly_at(coeffs, u, i0):
    v = 0
    for c in coeffs:
        v = (v*u + scalar(s.sympify(c), i0)) % P
    return v


def rref(A):
    A = A.copy() % P
    pivots = []
    for j in range(A.shape[1]):
        r = len(pivots)
        nz = np.flatnonzero(A[r:, j])
        if not len(nz):
            continue
        i = r + int(nz[0])
        A[[r, i], :] = A[[i, r], :]
        A[r, :] = A[r, :] * pow(int(A[r, j]), -1, P) % P
        c = A[:, j].copy()
        c[r] = 0
        A = (A - c[:, None] * A[r:r + 1, :]) % P
        pivots.append(j)
        if len(pivots) == A.shape[0]:
            break
    return A, pivots


def null(A):
    R, pivots = rref(A)
    free = [j for j in range(A.shape[1]) if j not in pivots]
    Z = np.zeros((A.shape[1], len(free)), dtype=np.int64)
    for j, k in enumerate(free):
        Z[k, j] = 1
        Z[pivots, j] = -R[:len(pivots), k]
    assert not np.any(A @ Z % P)
    return Z % P, pivots


def det(A):
    return int(DomainMatrix.from_Matrix(s.Matrix(A.tolist())).convert_to(s.GF(P)).det()) % P


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    assert s.isprime(P) and I**2 % P == P - 1
    al, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json")
    atlas, th = read("p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json",
                     "233cb6ea4d3e543b2186c7203ef8386b51635f6c1c1160e95d9c27a681df0611")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", al["graph_atlas_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", al["cross_arrays_sha256"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    src, _, _, refs = bind()
    data = []
    for i, (d, ch) in enumerate(zip(src, raw["individual"])):
        B0 = mf(16, 6, ch["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        K = [k.extract(list(range(14)), list(range(2, 18))) for k in d["K"]]
        B = [G * (da(k) * d["Si"] * B0).to_Matrix() for k in K]
        J = mf(14, 6, ch["chiral_free_probes"])
        Z = [(mf(3, 14, a) * J).to_Matrix() for a in ch["visible_invisible_factor_coefficients"]]
        Z = [Z[0][h, :].col_join(Z[1][h, :]) / w for h, w in enumerate((4, 2, 4))]
        assert Z[1][:, :2] == s.I / 2 * s.eye(2) and Z[1][:, 2:].is_zero_matrix
        assert all(Z[h][:, :2].is_zero_matrix and B[h][4:12, :2].is_zero_matrix for h in (0, 2))
        Gp = G * mf(16, 6, ch["mismatch_adjoint_join"]).to_Matrix()
        for j, off in enumerate((2*i, 4, 12+2*i)):
            want = s.zeros(16, 2)
            want[off:off+2, :] = mu if i == 1 and j == 1 else s.eye(2)
            assert Gp[:, 2*j:2*j+2] == want
        D = [Z[1][:, :2].inv() * Z[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h, a in zip((0, 2), D)]
        gram = [[G * (da(x) * d["Si"] * y).to_Matrix() * G.conjugate().T for y in K] for x in K]
        data.append((B, H, D, gram))

    def ambient(case, u, i0):
        g0 = np.array([1, u], dtype=np.int64)
        g1 = g0 @ mat(mu, i0) % P
        F = np.zeros((4, 16), dtype=np.int64)
        for j, off, line in zip(range(4), (0, 2, 12, 14), (g0, g1, g0, g1)):
            F[j, off:off + 2] = line
        amps = np.array([[poly_at(z, u, i0) for z in row] for row in case["outer_amplitude_frame"]],
                        dtype=np.int64)
        E = amps @ F % P
        m = np.zeros((1, 16), dtype=np.int64)
        m[0, 4:6] = g0
        projection = np.vstack([E, m])
        A, C, transfers = np.zeros((16, 14), dtype=np.int64), np.zeros((16, 3), dtype=np.int64), []
        for i, (b, h, d, _) in enumerate(data):
            B, H, D = [list(map(lambda z: mat(z, i0), L)) for L in (b, h, d)]
            R = E @ B[1][:, 2:] % P
            assert len(rref(R)[1]) == 2
            j0, h0 = next((j, h) for j in range(2) for h in range(2) if amps[j, 2*h+i])
            beta = (E[j0, :] @ B[2*h0][:, :2]) * pow(int(amps[j0, 2*h0+i]), -1, P) % P
            for j in range(2):
                r = 8*i + 4*j
                A[r:r+4, :6] = H[j][6:12, :].T
                A[r:r+4, 6+4*i+2*j:8+4*i+2*j] = R.T
                rhs = -(projection @ H[j])
                rhs[2, :] -= beta @ D[j]
                C[r:r+4, :] = rhs.T
            transfers.append((B, H, D, beta))
        reduced, pivots = rref(np.column_stack([A, C]))
        assert len(pivots) == case["coefficient_rank"] == 12 and max(pivots) < 14
        X = np.zeros((14, 3), dtype=np.int64)
        X[pivots, :] = reduced[:12, 14:]
        assert not np.any((A @ X - C) % P)
        K, _ = null(A)
        assert K.shape[1] == 2 and len(rref(K[:6, :])[1]) == 2
        V = np.vstack([projection, np.zeros((2, 16), dtype=np.int64)])
        V[:3, 6:12] = X[:6, :].T
        V[3:, 6:12] = K[:6, :].T
        mismatch = []
        for i, (B, H, D, beta) in enumerate(transfers):
            blocks = []
            for j in range(3):
                graph = np.zeros(5, dtype=np.int64)
                if j == 1:
                    graph[2] = 1
                    probes = V @ B[1][:, 2:]
                else:
                    h = j // 2
                    graph[:2] = amps[:, 2*h+i]
                    probes = V @ H[h]
                    probes[2, :] += beta @ D[h]
                blocks.append(np.column_stack([graph, probes]) % P)
            assert len(rref(np.vstack(blocks))[1]) == 3
            mismatch.append(blocks)
        return V, mismatch, pivots

    records = []
    for c, u0 in zip(atlas["pure_outer_slice_lift_cases"], (398, 831, 324)):
        x = s.symbols("x")
        factor = s.Poly.from_list(list(map(s.sympify, c["graph_factor"])), x, domain=s.QQ)
        assert factor.is_irreducible and factor.degree() in (1, 2)
        assert factor.degree() == 1 or s.discriminant(factor) > 0  # adjoint fixes the graph root
        assert poly_at(c["graph_factor"], u0, I) == 0
        V, L, piv = ambient(c, u0, I)
        W, LB, piv_conj = ambient(c, u0, -I)
        assert piv == piv_conj
        U = np.column_stack([np.eye(4, dtype=np.int64), LIFT])
        V4, W4 = U @ V % P, U @ W % P
        LL = [np.vstack([U @ blk % P for blk in a]) for a in L]
        RB = [np.vstack([U @ blk % P for blk in a]) for a in LB]
        N = [null(Z.T)[0] for Z in LL]
        NB = [null(Z.T)[0] for Z in RB]
        KL, kpl = null(np.column_stack(LL).T)
        KR, kpr = null(np.column_stack(RB).T)
        assert len(kpl) == len(kpr) == 6 and all(K.shape[1] == 9 for K in N + NB)
        grams = [np.block([[V4 @ mat(M, I) @ W4.T % P for M in row] for row in gram])
                 for _, _, _, gram in data]
        diff = KL.T @ (grams[0]-grams[1]) @ KR % P
        _, pcol = rref(diff)
        _, prow = rref(diff.T)
        assert len(pcol) == len(prow) == 2
        diff_det = det(diff[np.ix_(prow, pcol)])
        assert diff_det != 0
        # On this open pivot chart these are the true radicals if the rank-one
        # core condition holds, since that condition forces rank(diff)<=2.
        left_rad = KL @ null(diff[:, pcol].T)[0] % P
        right_rad = KR @ null(diff[prow, :])[0] % P
        weights = [pow(4, -1, P), pow(2, -1, P), pow(4, -1, P)]
        tests = []
        for i in range(2):
            for A, B in ((left_rad, NB[i]), (N[i], right_rad)):
                for j in range(A.shape[1]):
                    for k in range(B.shape[1]):
                        w = sum(wt * np.outer(A[4*h:4*h+4, j], B[4*h:4*h+4, k])
                                for h, wt in enumerate(weights))
                        b = A[:, j] @ grams[i] @ B[:, k]
                        tests.append([*w.reshape(-1), b])
        tests = np.array(tests, dtype=np.int64) % P
        assert len(rref(tests[:, :16])[1]) == 16
        sel = rref(tests.T)[1]
        assert len(sel) == 17
        bad_det = det(tests[sel, :])
        assert bad_det != 0
        records.append(dict(graph_factor=c["graph_factor"], graph_image=u0, real_graph_roots=True,
                            affine_lift_coordinate=LIFT, ambient_lift_pivots=piv,
                            common_kernel_pivots=[kpl, kpr], ambient_dimension=5,
                            difference_minor_rows=prow, difference_minor_columns=pcol,
                            difference_minor=diff_det, metric_coefficient_bound=16,
                            augmented_minor_rows=sel, augmented_minor=bad_det))
    receipt = dict(schema="p05-full-visible-pure-outer-core-generic-no-v1",
                   pure_atlas_sha256=th, aligned_sha256=ah, coframe_sha256=gh,
                   cross_arrays_sha256=rh, source=refs, split_prime=P, i_image=I, cases=records,
                   scope="nonempty generic obstruction in each of the four pure-outer graph fibres; rank-drop and zero-minor loci are not excluded")
    b = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__ == "__main__":
    main()
