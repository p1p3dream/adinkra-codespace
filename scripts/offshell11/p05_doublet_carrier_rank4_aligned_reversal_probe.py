"""Exact reciprocal transverse lift, signed TN directions and divided singular bound."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from p05_doublet_carrier_rank4_aligned_outer_two_mixed_lift_no import mat, rref
from p05_doublet_carrier_rank4_aligned_slot_split_singular_finite import (
    I0, P, U0, build_probe_forms, det, interpolate,
)
from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    prior, th = read("p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no-20261202.json",
                     "df8b0424494894abba92ecda142275ebc80554afdb4e9e7d34a9a277dd7440d3")
    al, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", al["graph_atlas_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", al["cross_arrays_sha256"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    u, r, z = s.symbols("u r z")
    src, _, _, refs = bind()
    data = []
    for d, child in zip(src, raw["individual"]):
        base = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        B = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * base).to_Matrix()
             for K in d["K"]]
        J = mf(14, 6, child["chiral_free_probes"])
        iz = [(mf(3, 14, a) * J).to_Matrix() for a in child["visible_invisible_factor_coefficients"]]
        iz = [iz[0][h, :].col_join(iz[1][h, :]) / a for h, a in enumerate((4, 2, 4))]
        assert iz[1][:, :2] == s.I / 2 * s.eye(2) and iz[1][:, 2:].is_zero_matrix
        assert B[1][4:12, 2:].is_zero_matrix
        assert all(B[h][4:12, :2].is_zero_matrix and iz[h][:, :2].is_zero_matrix for h in (0, 2))
        D = [iz[1][:, :2].inv() * iz[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h, a in zip((0, 2), D)]
        data.append((B, H, D))
    B0, H0, D0 = data[0]
    B1, H1, D1 = data[1]
    assert H0[0][6:12, :] == H1[1][6:12, :] and H0[1][6:12, :] == H1[0][6:12, :]
    TN = H0[0][6:12, :].row_join(H0[1][6:12, :])
    assert TN.rank() == 6
    N = s.Matrix.hstack(*TN.nullspace())
    NA, NB = N[:4, :], N[4:, :]

    def basis(expressions, variables):
        e = [s.expand(x) for x in expressions]
        if variables:
            return tuple(a.as_expr() for a in s.groebner(e, *variables, domain=s.QQ_I).polys)
        return (s.S.One,) if any(e) else ()

    records = []
    for graph_inf in (False, True):
        gl = s.Matrix([[0, 1]] if graph_inf else [[1, u]])
        F = s.zeros(4, 16)
        for j, start, line in zip(range(4), (0, 2, 12, 14), (gl, gl * mu, gl, gl * mu)):
            F[j, start:start + 2] = line
        middle = s.zeros(1, 16)
        middle[0, 4:6] = gl
        for slot in ("interior", "first_axis", "second_axis"):
            a, b = {"interior": (1, r), "first_axis": (1, 0), "second_axis": (0, 1)}[slot]
            E = s.Matrix([[a, b, 0, 0], [0, 0, b, a]]) * F
            R = (E * B0[1][:, 2:]).applyfunc(s.expand)
            RR = (E * B1[1][:, 2:]).applyfunc(s.expand)
            assert RR[0, :] == R[1, :] and RR[1, :] == R[0, :]
            variables = tuple([u] * (not graph_inf) + [r] * (slot == "interior"))
            K = (R * NA).col_join(R * NB)
            mins = [K[list(rows), :].det(method="domain-ge") for rows in combinations(range(4), 2)]
            assert basis(mins, variables) == (1,)

            fl, dl = (E[0, :] * B0[0][:, :2]).applyfunc(s.expand), (E[1, :] * B0[2][:, :2]).applyfunc(s.expand)
            fr, dr = (E[0, :] * B1[0][:, :2]).applyfunc(s.expand), (E[1, :] * B1[2][:, :2]).applyfunc(s.expand)
            if slot == "interior":  # r!=0; columns clearing the two graph amplitudes
                b0, b1, scale = r * fl, fr, r
                v0, v1 = r * fl - dl, fr - r * dr
            elif slot == "first_axis":
                b0, b1, scale = fl, dr, 1
                v0, v1 = dl, fr
            else:
                b0, b1, scale = dl, fr, 1
                v0, v1 = fl, dr
            C, old = [], []
            for j in (0, 1):
                diff = H0[j] - H1[1 - j]
                W = [v0 * D0[j], -v1 * D1[1 - j],
                     scale * middle * diff + b0 * D0[j] - b1 * D1[1 - j]]
                Z = [E[0, :] * diff, E[1, :] * diff]
                for ids in combinations(range(4), 3):
                    def wedge(w):
                        return s.expand(R[:, list(ids)].col_join(w[:, list(ids)]).det(method="domain-ge"))
                    C.append([wedge(w) for w in W])
                    old.append([wedge(w) for w in Z])
            C = s.Matrix(C)
            assert s.Matrix(old).is_zero_matrix
            for rows in combinations(range(8), 2):
                for cols in combinations(range(3), 2):
                    assert s.expand(C[list(rows), list(cols)].det()) == 0
            support = basis(v0, variables)
            assert support == basis(v1, variables)
            assert support == basis(C[:, 0], variables)
            assert support == basis(C[:, 1], variables)
            assert support == basis(C[:, 2].col_join(C[:, 0]), variables)
            records.append(dict(graph_infinity=graph_inf, slot_chart=slot,
                                reciprocal_TN_quotient_surjective=True, paired_difference_rank_cap=1,
                                old_projected_sources_paired_difference_zero=True,
                                coefficient_zero_locus=list(map(str, support))))
            if not graph_inf and slot == "interior":
                K0 = mat(C.subs({u: U0, r: 1}))
                assert len(rref(K0[:, :2])[1]) == len(rref(K0)[1]) == 1
                # Neither middle profile vanishes anywhere on the singular graph fibre.
                vq = [s.Poly(f.subs(u, U0), r) for f in v0]
                vc = [[int(mat(s.Matrix([[f.nth(j)]]))[0, 0]) for j in range(3)] for f in vq]
                V = np.zeros((4, 4), dtype=np.int64)
                for slot_i, row in enumerate(vc):
                    V[2*slot_i, :3] = row
                    V[2*slot_i+1, 1:] = row
                vres = det(V)
                assert vres != 0
                signed = []
                for sign in (1, -1):
                    h = R[0, :] + sign * R[1, :]
                    p = s.Poly(s.expand((h * NA).col_join(h * NB).det()).subs(u, U0), r)
                    c = [int(mat(s.Matrix([[p.nth(j)]]))[0, 0]) for j in range(3)]
                    assert c[0] != 0 and c[2] != 0 and (c[1]**2 - 4*c[0]*c[2]) % P != 0
                    signed.append(dict(sign=sign, coefficient_residues=c,
                                       discriminant=(c[1]**2-4*c[0]*c[2]) % P))

    # The generic reciprocal lift makes the full augmented matrix rank <=16
    # along the reversal divisor. Its 18-minor therefore has two such factors.
    tn, lift, _ = build_probe_forms()
    q = interpolate([tn(1, 1, 1, j) for j in range(3)])
    d = interpolate([lift(1, 1, 1, j) for j in range(7)])
    D2 = s.Poly.from_list(list(map(int, d[::-1])), z, modulus=P).exquo(s.Poly((1-z)**2, z, modulus=P))
    assert D2.degree() == 4
    dc = [int(D2.nth(j)) % P for j in range(5)]
    syl = np.zeros((6, 6), dtype=np.int64)
    for j in range(4):
        syl[j, j:j+3] = q
    for j in range(2):
        syl[4+j, j:j+5] = dc
    result = det(syl)
    assert q[-1] != 0 and result != 0
    receipt = dict(schema="p05-full-visible-four-aligned-reversal-signed-probe-gate-v1",
                   prior_singular_atlas_sha256=th, aligned_sha256=ah, coframe_sha256=gh,
                   literal_cross_sha256=rh, source=refs, charts=records,
                   split_prime=P, i_image=I0, graph_image=U0,
                   singular_profile_nonvanishing_resultant=vres, signed_TN_quadratics=signed,
                   doubly_divided_lift_coefficients=dc, divided_resultant_mod_prime=result,
                   singular_nonreversal_resultant_degree=16,
                   max_nonreversal_projected_pairs_per_graph_root=8,
                   max_reversal_projected_pairs_per_singular_graph_root=4,
                   scope="reciprocal outer containment and signed TN screen, not the full six-probe or core match")
    b = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(b)
    print(sha256(b).hexdigest())


if __name__ == "__main__":
    main()
