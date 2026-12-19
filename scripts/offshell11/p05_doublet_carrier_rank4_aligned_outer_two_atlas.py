"""Exact probe strata for outer rank two over the aligned nonzero-middle kernel."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from sympy.polys.polyclasses import ANP

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def exact_rank(matrix, polynomial, mod_poly):
    """Gaussian row elimination in the stated irreducible QQ(i) field."""
    a = [[ANP(polynomial(v).rem(mod_poly).rep.to_list(), mod_poly.rep.to_list(), s.QQ_I)
          for v in row] for row in matrix.tolist()]
    pivots = []
    for col in range(matrix.cols):
        r = len(pivots)
        pivot = next((j for j in range(r, matrix.rows) if not a[j][col].is_zero), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        for j in range(r + 1, matrix.rows):
            if not a[j][col].is_zero:
                w = a[j][col] / a[r][col]
                a[j][col:] = [x - w * y for x, y in zip(a[j][col:], a[r][col:])]
        pivots.append(col)
        if len(pivots) == matrix.rows:
            break
    return pivots


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    options = ap.parse_args()
    aligned, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json",
                        "b39e8981937e351ea1f86ed6ec27b0639bd476a242dc7fb7b34aef997de07acc")
    older, ph = read("p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.json",
                      "84263cc6c363771333cfa20fed5632092a33fec7baa07ebaafb4817a08a28a45")
    tn, th = read("six-rank-three-tn-line-20261202.json",
                  "90ebfc597225abf6cd321bff4965c186e7d20478332fc33336e10cebccd91ef9")
    charts, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json",
                      aligned["graph_atlas_sha256"])
    arrays, bh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json",
                      aligned["cross_arrays_sha256"])
    sources, _, _, refs = bind()
    u = s.symbols("u")
    poly = lambda x: s.Poly(x, u, domain=s.QQ_I)
    ser = lambda p: list(map(str, p.all_coeffs()))
    deserialize = lambda xs: s.Poly.from_list(list(map(s.sympify, xs)), u, domain=s.QQ_I)
    P = deserialize(aligned["common_quartic"])
    assert P.is_irreducible and P == deserialize(older["quartic"])
    assert all((deserialize(x["determinant"]) * deserialize(x["inverse_mod_quartic"])).rem(P).is_one
               for x in older["cases"])
    assert all(s.sympify(x["outer_det"]) != 0 for x in tn["sides"])

    G = mf(16, 16, charts["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, charts["right_middle_change"]).to_Matrix()
    g = s.Matrix([[1, u]])
    gr = g * mu
    Q = s.zeros(4, 16)
    for j, (off, gg) in enumerate(zip((0, 2, 12, 14), (g, gr, g, gr))):
        Q[j, off:off + 2] = gg
    data, factor_data = [], []
    for i, (d, child) in enumerate(zip(sources, arrays["individual"])):
        base = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        B = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * base).to_Matrix()
             for K in d["K"]]
        J = mf(14, 6, child["chiral_free_probes"])
        Z = [(mf(3, 14, v) * J).to_Matrix()
             for v in child["visible_invisible_factor_coefficients"]]
        Z = [Z[0][h, :].col_join(Z[1][h, :]) / w for h, w in enumerate((4, 2, 4))]
        assert Z[1][:, :2] == s.I / 2 * s.eye(2)
        assert Z[1][:, 2:].is_zero_matrix and B[1][4:12, 2:].is_zero_matrix
        assert all(Z[h][:, :2].is_zero_matrix and B[h][4:12, :2].is_zero_matrix for h in (0, 2))
        D = [Z[1][:, :2].inv() * Z[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * m for h, m in zip((0, 2), D)]
        T = [(Q * B[h][:, :2]).applyfunc(s.expand) for h in (0, 2)]
        assert T[0][2:, :].is_zero_matrix and T[1][:2, :].is_zero_matrix
        partner = [T[h][2 * h + 1 - i, :] for h in range(2)]
        M = partner[0].T.row_join(-partner[1].T)
        w = (T[1][2 + i, :] - T[0][i, :]).T
        c = poly(M.det())
        a = poly(w.row_join(M[:, 1]).det())
        b = poly(M[:, 0].row_join(w).det())
        assert c.degree() == a.degree() == b.degree() == 2
        assert c.gcd(a).gcd(b).is_one
        data.append((B, D, H))
        factor_data.append((c, a, b, partner))

    cl, al, bl, _ = factor_data[0]
    cr, ar, br, _ = factor_data[1]
    assert cl.monic() == cr.monic()
    p = cl * cr - al * ar
    z = cl * cr - bl * br
    assert p.degree() == z.degree() == 4  # nonzero homogeneous values at infinity
    assert p.monic() == z.monic()
    regular = p.exquo(cl.monic()).monic()
    assert regular.degree() == 2 and regular.is_irreducible and regular.gcd(cl).is_one
    Ereg = s.Matrix([[cl.as_expr(), al.as_expr(), 0, 0], [0, 0, cl.as_expr(), bl.as_expr()]])
    cases = [(regular, Ereg)]
    exceptions = s.solve(cl.as_expr(), u)
    assert len(exceptions) == 2 and all(e.is_Rational for e in exceptions)
    for u0 in exceptions:
        singles = []
        for i, (_, _, _, partner) in enumerate(factor_data):
            allowed = [2 * h + 1 - i for h, v in enumerate(partner)
                       if v.subs(u, u0).is_zero_matrix]
            assert len(allowed) == 1
            singles += allowed
        assert {j // 2 for j in singles} == {0, 1}
        cases.append((poly(u - u0), s.eye(4)[singles, :]))

    results = []
    for mod_poly, E in cases:
        red = lambda x: poly(x).rem(mod_poly).as_expr()
        refine = lambda m: m.applyfunc(red)
        amplitudes = refine(E)
        E = refine(amplitudes * Q)
        middle = s.Matrix([[0, 0, 0, 0, 1, u] + [0] * 10])
        full = E.col_join(middle)
        alpha = s.Matrix([0, 0, 1])
        A, C, R = s.zeros(16, 14), s.zeros(16, 3), []
        for i, (B, D, H) in enumerate(data):
            R.append(refine(E * B[1][:, 2:]))
            assert len(exact_rank(R[-1], poly, mod_poly)) == 2
            row, chan = next((j, h) for j in range(2) for h in range(2)
                             if amplitudes[j, 2 * h + i] != 0)
            amplitude = amplitudes[row, 2 * chan + i]
            beta = refine((E[row, :] * B[2 * chan][:, :2]) * poly(amplitude).invert(mod_poly).as_expr())
            for h in range(2):
                gslot = amplitudes[:, 2 * h + i]
                assert refine(E * B[2 * h][:, :2] - gslot * beta).is_zero_matrix
                j = 2 * i + h
                A[4 * j:4 * j + 4, :6] = H[h][6:12, :].T
                A[4 * j:4 * j + 4, 6 + 2 * j:8 + 2 * j] = R[-1].T
                C[4 * j:4 * j + 4, :] = refine(-(full * H[h] + alpha * beta * D[h])).T
        assert len(exact_rank(R[0].col_join(R[1]), poly, mod_poly)) == 2
        piv = exact_rank(A, poly, mod_poly)
        aug_piv = [exact_rank(A.row_join(C[:, j]), poly, mod_poly) for j in range(3)]
        assert len(piv) == 12
        results.append(dict(graph_factor=ser(mod_poly),
                            outer_amplitude_frame=[[ser(poly(x).rem(mod_poly)) for x in row]
                                                   for row in amplitudes.tolist()],
                            tn_lift_coefficient_pivots=piv,
                            rhs_augmented_pivots=aug_piv, coefficient_rank=len(piv),
                            rhs_augmented_ranks=list(map(len, aug_piv)),
                            transverse_probe_lift_fails=len(aug_piv[-1]) > len(piv)))
    assert all(j["rhs_augmented_ranks"] == [12, 12, 12] for j in results)
    receipt = dict(schema="p05-full-visible-rank-four-aligned-outer-two-probe-atlas-v1",
                   aligned_sha256=ah, old_unit_minor_sha256=ph, tn_outer_square_sha256=th,
                   coframe_sha256=gh, raw_probe_arrays_sha256=bh, source=refs,
                   both_middle_to_outer_rank_one_excluded=True,
                   shared_middle_factorization_polynomial=ser(p.monic()),
                   pure_outer_slice_lift_cases=results,
                   scope="nonzero aligned middle, outer projection rank 2; simultaneous pure-outer slices reduce to four graph points and pass this six-probe lift only; general response ranks 1/2 and non-pure slices open")
    raw = (json.dumps(receipt, indent=2) + "\n").encode()
    options.out.write_bytes(raw)
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
