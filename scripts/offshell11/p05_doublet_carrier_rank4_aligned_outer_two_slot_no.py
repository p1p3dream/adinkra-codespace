"""Exclude a rank-two physical slot in the aligned two-by-two response branch."""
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
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", al["graph_atlas_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", al["cross_arrays_sha256"])
    lines, lh = read("p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json", al["line_atlas_sha256"])
    tn, th = read("p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json",
                  "944da58d4f8b5afccd6321b796ba673a223e4b7d1aecd9769c40104e5d1a656f")
    u = s.symbols("u")
    poly = lambda z: s.Poly(z, u, domain=s.QQ_I)
    ser = lambda q: list(map(str, q.all_coeffs()))
    parse = lambda xs: s.Poly.from_list(list(map(s.sympify, xs)), u, domain=s.QQ_I)
    P = parse(al["common_quartic"])
    assert P.degree() == 4 and P.is_irreducible

    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    gl = s.Matrix([[1, u]])
    F = s.zeros(4, 16)
    for r, start, line in zip(range(4), (0, 2, 12, 14), (gl, gl * mu, gl, gl * mu)):
        F[r, start:start + 2] = line
    src, _, _, refs = bind()
    projections = []
    for i, (d, ch) in enumerate(zip(src, raw["individual"])):
        B0 = mf(16, 6, ch["base_cross_probes"]).extract(list(range(14)), [0, 1])
        J = mf(14, 6, ch["chiral_free_probes"])
        for coeff in ch["visible_invisible_factor_coefficients"]:
            assert (mf(3, 14, coeff) * J).extract([0, 2], [0, 1]).is_zero_matrix
        graph_maps = G * mf(16, 6, ch["mismatch_adjoint_join"]).to_Matrix()
        slots = []
        for a, h in enumerate((0, 2)):
            off = 2 * a
            const = G * (da(d["K"][h].extract(list(range(14)), list(range(2, 18)))) * d["Si"] * B0).to_Matrix()
            assert const[4:12, :].is_zero_matrix
            H = (F * const).applyfunc(s.expand)
            assert H[[r for r in range(4) if r // 2 != a], :].is_zero_matrix
            ga = graph_maps[:, 2 * h:2 * h + 2]
            want = s.zeros(16, 2)
            j = (0, 12)[a] + 2 * i
            want[j:j + 2, :] = s.eye(2)
            assert ga == want
            scalar = s.zeros(2, 1)
            scalar[i] = 1
            slots.append(scalar.row_join(H[off:off + 2, :]))
        projections.append(slots)
    maps = [(F * G * mf(16, 4, e["middle_to_outer_probe_map"]).to_Matrix()).applyfunc(s.expand)
            for e in lines["mixed_mismatch_cases"]]
    Jrev = s.eye(4)[::-1, :]
    assert (maps[1] - Jrev * maps[0]).applyfunc(s.expand).is_zero_matrix
    assert all(poly(M.det(method="domain-ge")).monic() == P for M in maps)
    assert all(M.diff(u).det() != 0 for M in maps)

    A, B = [mf(6, 4, x).to_Matrix() for x in tn["cases"][0]["outer_maps"]]
    Br, Ar = [mf(6, 4, x).to_Matrix() for x in tn["cases"][1]["outer_maps"]]
    assert A == Ar and B == Br
    TN = A.row_join(B)
    assert TN.rank() == 6
    N = s.Matrix.hstack(*TN.nullspace())
    assert N.shape == (8, 2)

    def unit_det(h, f):
        red = lambda z: poly(z).rem(f).as_expr()
        mat = (h * N[:4, :]).col_join(h * N[4:, :]).applyfunc(red)
        det = poly(mat.det()).rem(f)
        inv = det.invert(f)
        assert (det * inv).rem(f).is_one
        return dict(det=ser(det), inverse=ser(inv))

    cases = []
    for a in range(2):
        ns = [Y[0, :].cross(Y[1, :]).T for Y in [projections[i][a] for i in range(2)]]
        other = (projections[0][1 - a] * ns[0]).row_join(projections[1][1 - a] * ns[1])
        f = poly(other.det(method="domain-ge"))
        assert f.degree() == 4 and f.gcd(P).is_one
        factors = f.factor_list()[1]
        assert sorted((p.degree(), multiplicity) for p, multiplicity in factors) == [(1, 1), (1, 1), (2, 1)]
        ix = [2 * a, 2 * a + 1]
        K = maps[0][ix, :].col_join(maps[1][ix, :])
        d = poly(K.det(method="domain-ge"))
        assert d.degree() == 4 and d.monic() == P
        red = lambda z: poly(z).rem(P).as_expr()
        Kq = K.applyfunc(red)
        assert len(exact_rank(Kq, poly, P)) == 3
        assert all(len(exact_rank(M[ix, :], poly, P)) == 2 for M in maps)
        adj = Kq.adjugate().applyfunc(red)
        w = next(adj[r, :] for r in range(4) if any(adj[r, :]))
        assert (w * Kq).applyfunc(red).is_zero_matrix
        h = (w[:, :2] * maps[0][ix, :]).applyfunc(red)
        assert any(h)
        pure = unit_det(h, P)

        special = []
        for Q, _ in factors:
            red = lambda z: poly(z).rem(Q).as_expr()
            T = other.applyfunc(red)
            assert len(exact_rank(T, poly, Q)) == 1
            j = next(j for j in range(2) if any(T[:, j]))
            b = s.Matrix([[T[1, j], -T[0, j]]])
            assert (b * T).applyfunc(red).is_zero_matrix
            record = []
            for sign in (1, -1):
                rev = s.Matrix([[b[0, 1], b[0, 0]]]) * sign
                e = rev.row_join(b) if a == 0 else b.row_join(rev)
                assert e * Jrev == sign * e
                h = (e * maps[0]).applyfunc(red)
                assert any(h)
                record.append(dict(reversal_sign=sign, **unit_det(h, Q)))
            special.append(dict(graph_factor=ser(Q.monic()), partner_slot_kernel_column=j, signs=record))
        cases.append(dict(full_slot=a, complement_constraint_det=ser(f),
                          single_slot_joined_response_det=ser(d),
                          pure_slot_TN_unit=pure, special=special))
    receipt = dict(schema="p05-full-visible-four-aligned-outer-two-excludes-full-physical-slot-v1",
                   aligned_sha256=ah, coframe_sha256=gh, literal_cross_sha256=rh,
                   line_maps_sha256=lh, TN_maps_sha256=th, source=refs, cases=cases,
                   scope="nonzero aligned common middle, original (1,1), augmented (3,3), outer rank 2 with response ranks (2,2); each of the two physical outer slots on ker middle must have rank one")
    raw_bytes = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(raw_bytes)
    print(sha256(raw_bytes).hexdigest())


if __name__ == "__main__":
    main()
