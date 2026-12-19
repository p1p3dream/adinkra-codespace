"""Literal projective obstruction to an augmented-rank-two side in the aligned chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import TYPES, bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    atlas, atlas_hash = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json",
                            "5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e")
    lines, lines_hash = read("p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json",
                            "e7238232554ac4ddacffda21127a6e83bdf8ef973ebfddafafc419ef883ee9ab")
    cross, cross_hash = read("p05_doublet_carrier_rank3_cross_pencil-20261202.json",
                             lines["cross_pencil_sha256"])
    arrays, array_hash = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json",
                              cross["matrix_sha256"])
    _, tn_line_hash = read("six-rank-three-tn-line-20261202.json")
    _, tn_plane_hash = read("p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.json",
                           "5ba8843bd5f473772f27c50906f8350dcb3964f1c35e5ee32e024fef7c94c4cf")
    Ginv = mf(16, 16, atlas["coframe_inverse"])
    mu = mf(2, 2, atlas["right_middle_change"]).to_Matrix()
    source, _, _, refs = bind()
    u = s.symbols("u")
    poly = lambda value: s.Poly(value, u, domain=s.QQ_I)
    coeffs = lambda value: list(map(str, value.all_coeffs()))
    P = s.Poly.from_list(list(map(s.sympify, lines["aligned_factor"])), u, domain=s.QQ_I)
    assert P.degree() == 4 and P.is_irreducible
    reduce = lambda value: poly(value).rem(P).as_expr()
    g = s.Matrix([[1, u]])
    g_right = g * mu
    frame = s.zeros(4, 16)
    for row, (start, line) in enumerate(zip((0, 2, 12, 14), (g, g_right, g, g_right))):
        frame[row, start:start + 2] = line
    frame = frame * Ginv.to_Matrix()
    maps = [mf(16, 4, c["middle_to_outer_probe_map"]).to_Matrix()
            for c in lines["mixed_mismatch_cases"]]
    outer_rows = [0, 1, 2, 3, 12, 13, 14, 15]
    coframe_maps = [Ginv.to_Matrix() * M for M in maps]
    assert all((M[4:12, :]).is_zero_matrix for M in coframe_maps)
    assert coframe_maps[0].row_join(coframe_maps[1])[outer_rows, :].rank() == 8
    cases = []
    for i, d in enumerate(source):
        M = frame * maps[i]
        det = poly(M.det(method="domain-ge"))
        assert det.degree() == 4 and det.monic() == P.monic()
        assert M.diff(u).det() == det.LC() != 0  # left infinity, right line homogeneous
        Mfield = M.applyfunc(reduce)
        adj = Mfield.adjugate().applyfunc(reduce)
        j = next(k for k in range(4) if any(adj[k, :]))
        kernel = adj[j, :]
        pivot = next(k for k, x in enumerate(kernel) if x != 0)
        pin = poly(kernel[pivot])
        assert (pin * pin.invert(P)).rem(P).is_one
        assert (kernel * Mfield).applyfunc(reduce).is_zero_matrix
        q = (kernel * frame).applyfunc(reduce)

        child = arrays["individual"][i]
        D = mf(16, 6, child["mismatch_adjoint_join"])
        B0 = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), [0, 1])
        J = mf(14, 6, child["chiral_free_probes"])
        for coeff in child["visible_invisible_factor_coefficients"]:
            assert (mf(3, 14, coeff) * J).extract([0, 2], [0, 1]).is_zero_matrix
        rows = []
        for channel in (0, 2):
            K = d["K"][channel].extract(list(range(14)), list(range(2, 18)))
            T = da(K) * d["Si"] * B0
            assert (Ginv * T).extract(list(range(4, 12)), [0, 1]).is_zero_matrix
            C = D[:, 2 * channel:2 * channel + 2].hstack(T)
            assert (Ginv * C).extract(list(range(4, 12)), list(range(4))).is_zero_matrix
            rows.append((q * C.to_Matrix()).applyfunc(reduce))
        projection = rows[0].col_join(rows[1])
        cols = [0, 2]
        wedge = poly(projection[:, cols].det()).rem(P)
        inv = wedge.invert(P)
        assert (wedge * inv).rem(P).is_one
        cases.append(dict(isotype=TYPES[i], homogeneous_determinant=coeffs(det),
                          infinity_determinant=str(det.LC()), adjugate_row=j,
                          left_kernel=[coeffs(poly(x)) for x in kernel], unit_pivot=pivot,
                          unit_pivot_inverse=coeffs(pin.invert(P)),
                          graph_middle_projection=[[coeffs(poly(x)) for x in row]
                                                   for row in projection.tolist()],
                          minor_columns=cols, minor=coeffs(wedge), inverse=coeffs(inv)))
    out = dict(schema="p05-full-visible-four-aligned-augmented-two-exclusion-v1",
               graph_atlas_sha256=atlas_hash, line_atlas_sha256=lines_hash,
               cross_sha256=cross_hash, cross_arrays_sha256=array_hash, source=refs,
               tn_line_sha256=tn_line_hash, tn_plane_sha256=tn_plane_hash,
               common_quartic=coeffs(P), joined_middle_to_outer_rank=8, cases=cases,
               scope="fixed c=0, full visible and total rank four, original (1,1), nonzero common middle; neither augmented side can have rank two")
    data = (json.dumps(out, indent=2) + "\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
