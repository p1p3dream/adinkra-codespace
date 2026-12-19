"""Pin both mixed response orientations on the aligned outer-rank-two stratum."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_rank4_aligned_outer_two_atlas import exact_rank
from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    al, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json",
                  "b39e8981937e351ea1f86ed6ec27b0639bd476a242dc7fb7b34aef997de07acc")
    outer_two, oh = read("p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json",
                         "233cb6ea4d3e543b2186c7203ef8386b51635f6c1c1160e95d9c27a681df0611")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", al["graph_atlas_sha256"])
    arrays, ch = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", al["cross_arrays_sha256"])
    u, x, y = s.symbols("u x y")
    poly = lambda a: s.Poly(a, u, domain=s.QQ_I)
    parse = lambda a: s.Poly.from_list(list(map(s.sympify, a)), u, domain=s.QQ_I)
    P = parse(al["common_quartic"])
    assert P.is_irreducible
    ser = lambda a: list(map(str, poly(a).rem(P).all_coeffs()))
    red = lambda a: poly(a).rem(P).as_expr()
    mat = lambda A: A.applyfunc(red)
    inv = lambda a: poly(a).invert(P).as_expr()
    rank = lambda A: len(exact_rank(A, poly, P))

    def null(A):
        A = mat(A)
        R = A.copy()
        cols = []
        for j in range(A.cols):
            r = len(cols)
            k = next((i for i in range(r, A.rows) if R[i, j] != 0), None)
            if k is None:
                continue
            R.row_swap(r, k)
            R[r, :] = mat(R[r, :] * inv(R[r, j]))
            for i in range(A.rows):
                if i != r and R[i, j] != 0:
                    R[i, :] = mat(R[i, :] - R[i, j] * R[r, :])
            cols.append(j)
        free = [j for j in range(A.cols) if j not in cols]
        N = s.zeros(A.cols, len(free))
        for a, j in enumerate(free):
            N[j, a] = 1
            for r, i in enumerate(cols):
                N[i, a] = -R[r, j]
        assert mat(A * N).is_zero_matrix
        return N

    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    gl = s.Matrix([[1, u]])
    F = s.zeros(4, 16)
    for j, (start, line) in enumerate(zip((0, 2, 12, 14), (gl, gl * mu, gl, gl * mu))):
        F[j, start:start + 2] = line
    sources, _, _, refs = bind()
    data = []
    for i, (d, child) in enumerate(zip(sources, arrays["individual"])):
        B = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        T = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * B).to_Matrix()
             for K in d["K"]]
        J = mf(14, 6, child["chiral_free_probes"])
        iz = [(mf(3, 14, v) * J).to_Matrix() for v in child["visible_invisible_factor_coefficients"]]
        iz = [iz[0][h, :].col_join(iz[1][h, :]) / a for h, a in enumerate((4, 2, 4))]
        assert iz[1][:, :2] == s.I / 2 * s.eye(2) and iz[1][:, 2:].is_zero_matrix
        assert T[1][4:12, 2:].is_zero_matrix
        assert all(T[h][4:12, :2].is_zero_matrix and iz[h][:, :2].is_zero_matrix for h in (0, 2))
        D = [iz[1][:, :2].inv() * iz[h][:, 2:] for h in (0, 2)]
        H = [(T[h][:, 2:] - T[1][:, :2] * a)[6:12, :] for h, a in zip((0, 2), D)]
        gp = []
        for h in (0, 2):
            p = s.zeros(4, 1)
            p[h + i, 0] = 1
            gp.append(p.row_join(mat(F * T[h][:, :2])))
        data.append((gp, mat(F * T[1][:, 2:]), H, D))

    def rows(A):
        return [[ser(c) for c in r] for r in A.tolist()]

    records = []
    for i in range(2):
        j = 1 - i
        gp, M, H, D = data[i]
        gp2, M2, H2, _ = data[j]
        k = s.Matrix([[parse(v).as_expr() for v in al["cases"][i]["left_kernel"]]])
        assert mat(k * M).is_zero_matrix and rank(M) == 3
        Gk = mat((k * gp[0]).col_join(k * gp[1]))
        assert rank(Gk) == 2
        n = null(Gk)
        constraint = mat((gp[0] * n).row_join(gp[1] * n))
        assert rank(constraint) == 2
        E = null(constraint.T).T
        assert E.rows == 2
        R1, R2 = mat(E * M), mat(E * M2)
        assert (rank(R1), rank(R2), rank(R1.col_join(R2))) == (1, 2, 3)

        G1 = mat((E * gp[0]).col_join(E * gp[1]))
        G2 = mat((E * gp2[0]).col_join(E * gp2[1]))
        assert rank(G1) == rank(G2) == 2
        r = next(h for h in range(G1.rows) if G1[h, 0] != 0)
        prow = mat(G1[r, :] * inv(G1[r, 0]))
        mids = mat(G1 - G1[:, 0] * prow)
        v = next(mids[h, 1:] for h in range(mids.rows) if any(mids[h, 1:]))

        N1, N2 = null(R1), null(R2)
        a2 = mat((H2[0] * N2).row_join(H2[1] * N2))
        a1 = mat((H[0] * N1).row_join(H[1] * N1))
        b1 = mat((v * D[0] * N1).row_join(v * D[1] * N1))
        incompatible = a2.row_join(a1).col_join(s.zeros(1, a2.cols).row_join(b1))
        pivotes = exact_rank(incompatible, poly, P)
        assert len(pivotes) == 7
        TN = null(a2.T).T
        assert TN.rows == 2
        use = exact_rank(R2, poly, P)
        w0 = s.Matrix([[x, y]]) * mat(TN * H2[0])[:, use]
        w2 = s.Matrix([[x, y]]) * mat(TN * H2[1])[:, use]
        f = s.Poly(s.expand(w0.col_join(w2).det()), x, y)
        coeff = [red(f.coeff_monomial(mon)) for mon in (x*x, x*y, y*y)]
        assert coeff[2] != 0  # No point at [0:1].
        disc = red(coeff[1]**2 - 4 * coeff[0] * coeff[2])
        assert disc != 0
        records.append(dict(rank_one_side=i, pinned_outer_plane=rows(E), graph_middle_annihilator=rows(n),
                            response_ranks=[1, 2], joined_response_rank=3,
                            nonzero_TN_deviation_test_shape=list(incompatible.shape),
                            deviation_test_pivots=pivotes, TN_plane=rows(TN),
                            TN_line_binary_coefficients=list(map(ser, coeff)), discriminant=ser(disc)))
    receipt = dict(schema="p05-full-visible-rank-four-aligned-outer-two-mixed-v1",
                   aligned_sha256=ah, pure_atlas_sha256=oh, coframe_sha256=gh,
                   literal_cross_sha256=ch, source=refs, quartic=al["common_quartic"],
                   cases=records, scope="mixed (1,2)/(2,1) middle-to-outer response ranks only; pins full outer plane, forces zero TN middle deviation, and pins two TN lines per graph root/orientation; no core or full lift claimed")
    raw = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(raw)
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
