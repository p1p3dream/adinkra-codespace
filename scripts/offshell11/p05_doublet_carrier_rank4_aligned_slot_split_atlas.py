"""Projective TN and transverse atlases after the aligned slot split."""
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
    prior, ph = read("p05_doublet_carrier_rank4_aligned_outer_two_slot_no-20261202.json",
                     "26f42ad7ee1a7194281b14c47319e321d5ae251574ec4677c6cc03e57d875c42")
    al, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json", prior["aligned_sha256"])
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", prior["coframe_sha256"])
    lines, lh = read("p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json", prior["line_maps_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", prior["literal_cross_sha256"])
    tn, th = read("p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json", prior["TN_maps_sha256"])
    u, r, x, y = s.symbols("u r x y")
    poly = lambda z: s.Poly(z, u, domain=s.QQ_I)
    parse = lambda z: s.Poly.from_list(list(map(s.sympify, z)), u, domain=s.QQ_I)
    ser = lambda p: list(map(str, p.all_coeffs()))
    P = parse(al["common_quartic"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    gl = s.Matrix([[1, u]])
    F = s.zeros(4, 16)
    for j, start, line in zip(range(4), (0, 2, 12, 14), (gl, gl * mu, gl, gl * mu)):
        F[j, start:start + 2] = line
    source, _, _, refs = bind()
    maps = [(F * G * mf(16, 4, e["middle_to_outer_probe_map"]).to_Matrix()).applyfunc(s.expand)
            for e in lines["mixed_mismatch_cases"]]
    Jrev = s.eye(4)[::-1, :]
    assert (maps[1] - Jrev * maps[0]).applyfunc(s.expand).is_zero_matrix
    assert poly(maps[0].det(method="domain-ge")).monic() == P
    A, B = [mf(6, 4, v).to_Matrix() for v in tn["cases"][0]["outer_maps"]]
    T = A.row_join(B)
    assert T.rank() == 6
    N = s.Matrix.hstack(*T.nullspace())
    NA, NB = N[:4, :], N[4:, :]
    independent = NA.row_join(NB).det()
    assert independent != 0
    E = s.Matrix([[1, r, 0, 0], [0, 0, r, 1]])
    h = s.Matrix([[x, y]]) * E * maps[0]
    d = s.Poly(s.expand((h * NA).col_join(h * NB).det()), x, y)
    coeffs = [s.expand(d.coeff_monomial(k)) for k in (x*x, x*y, y*y)]
    assert all(s.Poly(z, u).degree() <= 2 and s.Poly(z, r).degree() <= 2 for z in coeffs)
    charts = []
    for iu, ir in [(False, False), (True, False), (False, True), (True, True)]:
        reduced = coeffs
        if iu:
            reduced = [z.coeff(u, 2) for z in reduced]
        if ir:
            reduced = [z.coeff(r, 2) for z in reduced]
        vars_ = [v for v, inf in [(u, iu), (r, ir)] if not inf]
        if vars_:
            reduced_basis = s.groebner(reduced, *vars_, domain=s.QQ_I)
            assert [p.as_expr() for p in reduced_basis.polys] == [1]
            charts.append(dict(graph_infinity=iu, slot_infinity=ir, groebner_basis=["1"]))
        else:
            assert any(reduced)
            charts.append(dict(graph_infinity=iu, slot_infinity=ir,
                               coefficient_values=list(map(str, reduced))))

    projected = []
    for i, (d0, child) in enumerate(zip(source, raw["individual"])):
        B0 = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), [0, 1])
        J = mf(14, 6, child["chiral_free_probes"])
        for coeff in child["visible_invisible_factor_coefficients"]:
            assert (mf(3, 14, coeff) * J).extract([0, 2], [0, 1]).is_zero_matrix
        mats = []
        for a, h0 in enumerate((0, 2)):
            T0 = G * (da(d0["K"][h0].extract(list(range(14)), list(range(2, 18)))) * d0["Si"] * B0).to_Matrix()
            assert T0[4:12, :].is_zero_matrix
            O = (F * T0).applyfunc(s.expand)
            assert O[[j for j in range(4) if j // 2 != a], :].is_zero_matrix
            gr = s.zeros(2, 1)
            gr[i, 0] = 1
            mats.append(gr.row_join(O[2 * a:2 * a + 2, :]))
        projected.append(mats)

    front = s.Matrix([[1, r]])
    rear = s.Matrix([[r, 1]])
    LM = (r * front * projected[0][0][:, 1:] - rear * projected[0][1][:, 1:]).applyfunc(s.expand)
    RM = (front * projected[1][0][:, 1:] - r * rear * projected[1][1][:, 1:]).applyfunc(s.expand)
    assert (LM + RM).is_zero_matrix
    exc = []
    for a in range(2):
        normals = [Z[0, :].cross(Z[1, :]).T for Z in [projected[i][a] for i in range(2)]]
        other = (projected[0][1 - a] * normals[0]).row_join(projected[1][1 - a] * normals[1])
        det = poly(other.det(method="domain-ge"))
        assert det == parse(prior["cases"][a]["complement_constraint_det"])
        assert det.degree() == 4 and det.gcd(P).is_one
        cases = []
        for factor, mult in det.factor_list()[1]:
            assert mult == 1
            red = lambda z: poly(z).rem(factor).as_expr()
            H = other.applyfunc(red)
            assert len(exact_rank(H, poly, factor)) == 1
            c = next(k for k in range(2) if any(H[:, k]))
            w = s.Matrix([[H[1, c], -H[0, c]]])
            assert (w * H).applyfunc(red).is_zero_matrix
            wj = s.Matrix([[w[0, 1], w[0, 0]]])
            A0, D0 = (wj, w) if a == 0 else (w, wj)
            ranks = [len(exact_rank((A0 * S0).col_join(D0 * S2), poly, factor))
                     for S0, S2 in projected]
            assert ranks == [1, 1]
            cases.append(dict(graph_factor=ser(factor.monic()), constrained_slot_line=list(map(str, w)),
                              ground_plane_projected_ranks=ranks))
        exc.append(dict(full_transverse_slot=a, exceptional_graph_points=cases))
    receipt = dict(schema="p05-full-visible-four-aligned-slot-split-atlas-v1",
                   prior_slot_sha256=ph, coframe_sha256=gh, aligned_sha256=ah,
                   line_maps_sha256=lh, literal_cross_sha256=rh, TN_maps_sha256=th, source=refs,
                   TN_right_kernel_split_join_det=str(independent),
                   reversal_invariant_TN_binary_coefficients=list(map(str, coeffs)),
                   no_whole_TN_fibre_charts=charts, opposite_projected_residuals=True,
                   exceptional_transverse_expansion_cases=exc,
                   scope="necessary reduction of the remaining (2,2) response chart; no full lift or core exclusion")
    data = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
