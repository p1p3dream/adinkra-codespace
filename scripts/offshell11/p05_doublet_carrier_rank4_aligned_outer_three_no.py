"""Projective Cramer/resultant certificate for the aligned outer-three probe atlas."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s

P = 1013
U0 = 627
I0 = 45  # 45**2 == -1 mod 1013
ROWS = (
    list(range(42)),
    [0, 1, 2, 4, 6, 7, 8, 9, 10, 11, 12, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23,
     24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36, 37, 38, 41, 42, 43, 44, 45, 46, 47],
)


def mod(z):
    def rat(x):
        return int(x.p) * pow(int(x.q), -1, P) % P
    re, im = z.as_real_imag()
    return (rat(re) + I0 * rat(im)) % P


def mat(M):
    return np.array([[mod(x) for x in row] for row in M.tolist()], dtype=np.int64)


def polyval(coeffs):
    a = 0
    for x in coeffs:
        a = (a * U0 + mod(s.sympify(x))) % P
    return a


def det(A):
    A = A.copy() % P
    n = len(A)
    v = 1
    for j in range(n):
        pivots = np.flatnonzero(A[j:, j])
        if not len(pivots):
            return 0
        i = j + int(pivots[0])
        if i != j:
            A[[i, j], :] = A[[j, i], :]
            v = -v
        k = int(A[j, j])
        v = v * k % P
        col = A[j + 1:, j] * pow(k, -1, P) % P
        A[j + 1:, j + 1:] = (A[j + 1:, j + 1:] - col[:, None] * A[j:j + 1, j + 1:]) % P
    return v


def interpolate(values, t):
    out = s.Poly(0, t, modulus=P)
    n = len(values)
    for j, v in enumerate(values):
        factors = [k for k in range(n) if k != j]
        divisor = int(s.prod(j - k for k in factors)) % P
        out += s.Poly(v * pow(divisor, -1, P) * s.prod(t - k for k in factors), t, modulus=P)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    assert s.isprime(P) and I0 * I0 % P == P - 1
    aligned, ah = read("p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.json",
                        "b39e8981937e351ea1f86ed6ec27b0639bd476a242dc7fb7b34aef997de07acc")
    older, fall = read("p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.json",
                       "84263cc6c363771333cfa20fed5632092a33fec7baa07ebaafb4817a08a28a45")
    assert older["quartic"] == aligned["common_quartic"]
    assert all(polyval(c["determinant"]) * polyval(c["inverse_mod_quartic"]) % P == 1
               for c in older["cases"])
    G, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json",
                 aligned["graph_atlas_sha256"])
    arrays, bh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json",
                      aligned["cross_arrays_sha256"])
    Gi = mf(16, 16, G["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, G["right_middle_change"]).to_Matrix()
    sources, _, _, refs = bind()

    # The characteristic-zero chart is over the irreducible aligned quartic field.
    # The local coefficient ring inverts only archived rational denominators,
    # all prime-to-P as checked by mod(). No parameter-dependent division.
    assert polyval(aligned["common_quartic"]) == 0
    ks = [[polyval(x) for x in case["left_kernel"]] for case in aligned["cases"]]
    coordinates = np.array([*ks, [1, 0, 0, 0], [0, 1, 0, 0]], dtype=np.int64)
    complement_det = det(coordinates)
    assert complement_det != 0
    graph = np.array([1, U0], dtype=np.int64)
    partner = graph @ mat(mu) % P
    frame = np.zeros((4, 16), dtype=np.int64)
    for j, (start, g) in enumerate(zip((0, 2, 12, 14), (graph, partner, graph, partner))):
        frame[j, start:start + 2] = g
    physical = coordinates @ frame % P
    data = []
    for i, (d, child) in enumerate(zip(sources, arrays["individual"])):
        base = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        b = [Gi * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * base).to_Matrix()
             for K in d["K"]]
        graph_join = Gi * mf(16, 6, child["mismatch_adjoint_join"]).to_Matrix()
        for channel, off in enumerate((2 * i, 4, 12 + 2 * i)):
            wanted = s.zeros(16, 2)
            wanted[off:off + 2, :] = mu if i == 1 and channel == 1 else s.eye(2)
            assert graph_join[:, 2 * channel:2 * channel + 2] == wanted
        probe = mf(14, 6, child["chiral_free_probes"])
        z = [(mf(3, 14, q) * probe).to_Matrix()
             for q in child["visible_invisible_factor_coefficients"]]
        z = [z[0][h, :].col_join(z[1][h, :]) / weight for h, weight in enumerate((4, 2, 4))]
        assert z[1][:, :2] == s.I / 2 * s.eye(2)
        assert z[1][:, 2:].is_zero_matrix
        assert b[1][4:12, 2:].is_zero_matrix
        assert all(z[h][:, :2].is_zero_matrix and b[h][4:12, :2].is_zero_matrix for h in (0, 2))
        D = [z[1][:, :2].inv() * z[h][:, 2:] for h in (0, 2)]
        H = [b[h][:, 2:] - b[1][:, :2] * v for h, v in zip((0, 2), D)]
        T = [b[h][:, :2] for h in (0, 2)]
        data.append((mat(b[1][:, 2:]), list(map(mat, H)), list(map(mat, D)), list(map(mat, T))))

    def system(x, y):
        E = np.vstack([physical[:2, :], x * physical[2, :] + y * physical[3, :]]) % P
        Ec = np.vstack([coordinates[:2, :], x * coordinates[2, :] + y * coordinates[3, :]]) % P
        aug = np.zeros((48, 43), dtype=np.int64)
        for i, (M, H, D, T) in enumerate(data):
            active = [1 - i, 2]
            R = E[active, :] @ M % P
            assert not np.any(E[i, :] @ M % P)
            off = 18 + i * 12
            for r in range(3):
                for a in range(2):
                    row = i * 24 + r * 8 + a * 4
                    block = aug[row:row + 4, :]
                    alpha = Ec[r, 2 * a + i]
                    middle = E[r, :] @ T[a] % P
                    block[:, r * 6:r * 6 + 6] = H[a][6:12, :].T
                    block[:, off:off + 4] = -alpha * np.eye(4, dtype=np.int64)
                    for j in range(2):
                        block[:, off + 4 + 2 * j:off + 6 + 2 * j] = -middle[j] * R.T
                    if r in active:
                        v = active.index(r)
                        block[:, off + 8 + 2 * v:off + 10 + 2 * v] = D[a].T
                    block[:, -1] = -E[r, :] @ H[a]
        return aug % P

    # A scaled third domain row gives weight 1 to its 6 lift entries.
    # V's second row has weight 1 and U's second column has weight -1.
    # The rest have weight zero. Replacing column j by rhs raises the
    # determinant degree by weight(j); weights cancel in U[a,j]*V[j,b].
    row_weights = [int(j % 24 >= 16) for j in range(48)]
    weights = [0] * 12 + [1] * 6 + ([0] * 4 + [0, -1, 0, -1] + [0, 0, 1, 1]) * 2
    t = s.symbols("t")
    polys = []
    records = []
    for index in ROWS:
        degree = sum(row_weights[j] for j in index) - sum(weights)
        assert degree >= 0

        def obstruction(x, y):
            S = system(x, y)[index, :]
            A, rhs = S[:, :42], S[:, 42]
            d = det(A)
            num = []
            for j in [22, 23, 26, 28]:  # left U[0,:], then left V[:,0]
                B = A.copy()
                B[:, j] = rhs
                num.append(det(B))
            return (num[0] * num[2] + num[1] * num[3] - d * d) % P

        values = [obstruction(1, j) for j in range(2 * degree + 1)]
        f = interpolate(values, t)
        assert f.degree() == 2 * degree
        infinity = obstruction(0, 1)
        assert int(f.LC()) % P == infinity != 0
        polys.append(f)
        records.append(dict(rows=index, homogeneous_degree=2 * degree, values=values,
                            infinity=infinity, finite_coefficients=list(map(int, f.all_coeffs()))))
    v, w, g0 = polys[0].gcdex(polys[1])
    assert g0.is_one and v * polys[0] + w * polys[1] == g0
    resultant = int(s.resultant(*polys)) % P
    assert resultant != 0
    receipt = dict(schema="p05-full-visible-rank-four-aligned-outer-three-no-v1",
                   aligned_atlas_sha256=ah, pair_probe_minor_sha256=fall, coframe_sha256=gh,
                   cross_arrays_sha256=bh, source=refs, split_prime=P, i_image=I0,
                   quartic_root=U0, complement_rows=[0, 1], complement_determinant=complement_det,
                   substituted_channel_equations=48, relaxed_unknowns=42, cases=records,
                   bezout=[list(map(int, v.all_coeffs())), list(map(int, w.all_coeffs()))],
                   resultant=resultant, condition="(U_left V_left)[0,0] = 1",
                   scope="nonzero aligned middle, original (1,1), augmented (3,3), outer projection of ker middle rank 3 only")
    raw = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(raw)
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
