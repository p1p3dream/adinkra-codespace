"""Test both canonical TN-anchor lifts at the four pure-outer graph points exactly."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from sympy.polys.polyclasses import ANP

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--drop-line-out", type=Path)
    ap.add_argument("--dependent-tn-out", type=Path)
    ap.add_argument("--pinned-rational-out", type=Path)
    ap.add_argument("--pinned-quadratic-out", type=Path)
    args = ap.parse_args()
    if not (args.out or args.drop_line_out or args.dependent_tn_out or args.pinned_rational_out or args.pinned_quadratic_out):
        ap.error("an output file is required")
    drop_atlas = drop_hash = None
    if args.drop_line_out:
        drop_atlas, drop_hash = read("p05_doublet_carrier_rank4_pure_outer_core_cut_atlas-20261202.json",
                                     "2a26db431c279bb9a6072e6c3df34ecfad5b1636329abcc3983b985d9f6d75fa")
    _, prior = read("p05_doublet_carrier_rank4_pure_outer_core_generic_no-20261202.json",
                    "d92dbd0ef3bea34be9d4ea410d22a2354131b7ef2140ff687419a9c0abb03096")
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
        D = [Z[1][:, :2].inv() * Z[h][:, 2:] for h in (0, 2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h, a in zip((0, 2), D)]
        gram = [[G * (da(x) * d["Si"] * y).to_Matrix() * G.conjugate().T for y in K] for x in K]
        data.append((B, H, D, gram))

    u = s.symbols("u")
    Q = s.QQ_I
    poly = lambda v: s.Poly(v, u, domain=Q)
    parse = lambda xs: s.Poly.from_list(list(map(s.sympify, xs)), u, domain=Q)
    records, drop_results, dependent_results, rational_results, quadratic_results = [], [], [], [], []
    for case_index, c in enumerate(atlas["pure_outer_slice_lift_cases"]):
        f = parse(c["graph_factor"])
        assert f.is_irreducible and f.degree() in (1, 2)
        assert f.degree() == 1 or s.discriminant(f.as_expr(), u) > 0
        mod = f.rep.to_list()

        def el(v):
            return ANP(poly(v).rem(f).rep.to_list(), mod, Q)

        def conv(M):
            return np.array([[el(a) for a in row] for row in M.tolist()], dtype=object)

        def conj(M):
            return np.vectorize(lambda v: ANP([Q.dtype(z.x, -z.y) for z in v.to_list()], mod, Q),
                                otypes=[object])(M)

        zero, one = el(0), el(1)
        zeros = lambda N, M: np.full((N, M), zero, dtype=object)
        anynz = lambda A: any(not v.is_zero for v in A.flat)

        def rr(A, lead_cols=None):
            A = A.copy()
            pivots = []
            for j in range(A.shape[1] if lead_cols is None else lead_cols):
                r = len(pivots)
                i = next((i for i in range(r, A.shape[0]) if not A[i, j].is_zero), None)
                if i is None:
                    continue
                A[[r, i], :] = A[[i, r], :]
                A[r, j:] = A[r, j:] / A[r, j]
                for i in range(A.shape[0]):
                    if i != r and not A[i, j].is_zero:
                        A[i, j:] = A[i, j:] - A[r, j:] * A[i, j]
                pivots.append(j)
                if len(pivots) == A.shape[0]:
                    break
            return A, pivots

        def null(A):
            R, pivots = rr(A)
            free = [j for j in range(A.shape[1]) if j not in pivots]
            Z = zeros(A.shape[1], len(free))
            for j, k in enumerate(free):
                Z[k, j] = one
                for a, i in enumerate(pivots):
                    Z[i, j] = -R[a, k]
            assert not anynz(A @ Z)
            return Z, pivots

        g0 = np.array([one, el(u)], dtype=object)
        g1 = g0 @ conv(mu)
        frame = zeros(4, 16)
        for j, off, line in zip(range(4), (0, 2, 12, 14), (g0, g1, g0, g1)):
            frame[j, off:off+2] = line
        amps = np.array([[el(parse(z).as_expr()) for z in row] for row in c["outer_amplitude_frame"]],
                        dtype=object)
        E = amps @ frame
        middle = zeros(1, 16)
        middle[0, 4:6] = g0
        physical = np.vstack([E, middle])
        A, C = zeros(16, 14), zeros(16, 3)
        maps = []
        for i, (b, h, d, _) in enumerate(data):
            B, H, D = [list(map(conv, L)) for L in (b, h, d)]
            R = E @ B[1][:, 2:]
            assert len(rr(R)[1]) == 2
            p, v = next((p, v) for p in range(2) for v in range(2) if not amps[p, 2*v+i].is_zero)
            beta = (E[p, :] @ B[2*v][:, :2]) / amps[p, 2*v+i]
            for j in range(2):
                r = 8*i + 4*j
                A[r:r+4, :6] = H[j][6:12, :].T
                A[r:r+4, 6+4*i+2*j:8+4*i+2*j] = R.T
                rhs = -(physical @ H[j])
                rhs[2, :] -= beta @ D[j]
                C[r:r+4, :] = rhs.T
            maps.append((B, H, D, beta))
        C0, p = rr(np.column_stack([A, C]))
        assert len(p) == 12 and p[-1] < 14
        lift = zeros(14, 3)
        lift[p, :] = C0[:12, 14:]
        assert not anynz(A @ lift - C)
        Q0, _ = null(A)
        assert Q0.shape[1] == 2 and len(rr(Q0[:6, :])[1]) == 2
        ambient = np.vstack([physical, zeros(2, 16)])
        ambient[:3, 6:12] = lift[:6, :].T
        ambient[3:, 6:12] = Q0[:6, :].T
        def mismatch(V):
            L = []
            middle_amplitude = V[:, 4]
            for i, (B, H, D, beta) in enumerate(maps):
                blocks = []
                graph_line = (g0 if i == 0 else g1)
                pivot = next(j for j in range(2) if not graph_line[j].is_zero)
                for j in range(3):
                    if j == 1:
                        graph = middle_amplitude
                        probes = V @ B[1][:, 2:]
                    else:
                        h = j // 2
                        start = (0, 12)[h] + 2*i
                        graph = V[:, start+pivot] / graph_line[pivot]
                        assert not anynz(V[:, start:start+2] - np.outer(graph,graph_line))
                        probes = V @ H[h] + np.outer(middle_amplitude,beta @ D[h])
                    blocks.append(np.column_stack([graph, probes]))
                L.append(np.vstack(blocks))
            return L

        L_a = mismatch(ambient)
        bc, amb_joint_pivots = null(np.column_stack(L_a).T)
        assert len(amb_joint_pivots) == 6
        ambient_conj = conj(ambient)
        gram_a = [np.block([[ambient @ conv(M) @ ambient_conj.T for M in row] for row in gram])
                  for _, _, _, gram in data]
        assert not anynz((gram_a[0] - gram_a[1])[8:10, :] @ conj(bc))
        fit = []
        for i, (_, _, _, grams0) in enumerate(data):
            for j in (0, 2):
                mat0 = ambient[3:, :] @ conv(grams0[1][j]) @ ambient_conj.T
                assert not anynz(mat0[:, 3:])
                Z = zeros(3, 4)
                Z[:, :2] = mat0[:, :3].T
                Z[:, 2+i] = -conj(L_a[i])[5*j:5*j+3, 0]
                fit.append(Z)
        T0, T_piv = null(np.vstack(fit))
        assert T0.shape == (4, 1) and anynz(T0[:2, :])
        q = T0[:2, 0] @ ambient[3:, :]
        tn_ranks = [len(rr(np.vstack([q @ H0 for H0 in H]))[1]) for _, H, _, _ in maps]
        assert tn_ranks == [2, 2]
        ser = lambda val: list(map(str, [Q.to_sympy(x) for x in val.to_list()]))
        pin = dict(ambient_common_kernel_pivots=amb_joint_pivots, graph_fit_pivots=T_piv,
                   homogeneous_TN_coordinates=[ser(x) for x in T0[:2, 0]],
                   graph_multipliers=[ser(x) for x in T0[2:, 0]], TN_outer_ranks=tn_ranks)
        A_difference = bc.T @ (gram_a[0]-gram_a[1]) @ conj(bc)
        dp = rr(A_difference)[1]
        assert len(dp) == 2
        principal = next((I for I in combinations(range(9), 2)
                          if len(rr(A_difference[np.ix_(I, I)])[1]) == 2), None)
        assert principal is not None
        P0 = A_difference[np.ix_(principal, principal)]
        P_inv, pp = rr(np.column_stack([P0, np.array([[one, zero], [zero, one]], dtype=object)]))
        assert pp == [0, 1]
        U0 = A_difference[:, list(principal)]
        assert not anynz(A_difference - U0 @ P_inv[:, 2:] @ conj(U0).T)
        radical = null(U0.T)[0]
        assert radical.shape == (9, 7)
        serA = lambda A: [[ser(v) for v in row] for row in A]
        cut = dict(common_kernel_basis=serA(bc), baseline_difference_rank=2,
                   difference_left_factor=serA(U0), difference_pairing_inverse=serA(P_inv[:, 2:]),
                   difference_ambient_radical_basis=serA(bc @ radical))
        tests = []
        weights = list(map(el, (s.Rational(1, 4), s.Rational(1, 2), s.Rational(1, 4))))

        def shared_equations(V, reverse):
            L = mismatch(V)
            n = V.shape[0]
            ix = ([*range(2*n, 3*n), *range(n, 2*n), *range(n)] if reverse else list(range(3*n)))
            L[1] = L[1][ix, :]
            cv = conj(V)
            grams = [np.block([[V @ conv(M) @ cv.T for M in row] for row in gram])
                     for _, _, _, gram in data]
            grams[1] = grams[1][np.ix_(ix, ix)]
            N = [null(Z.T)[0] for Z in L]
            assert all(F.shape[1] == 3*n - 3 for F in N)
            Kc, pivc = null(np.column_stack(L).T)
            Qc = conj(Kc)
            D = Kc.T @ (grams[0] - grams[1]) @ Qc
            dr, dc = len(rr(D)[1]), len(rr(D.T)[1])
            assert dr == dc
            if dr != 2:
                return dr, pivc, None
            Rleft = Kc @ null(D.T)[0]
            Rright = Qc @ null(D)[0]
            A0 = []
            for i in range(2):
                for X, Y in ((Rleft, conj(N[i])), (N[i], Rright)):
                    for a in range(X.shape[1]):
                        for b in range(Y.shape[1]):
                            metric = zeros(n, n)
                            for h, w in enumerate(weights):
                                metric += np.outer(X[n*h:n*h+n, a], Y[n*h:n*h+n, b]) * w
                            val = X[:, a] @ grams[i] @ Y[:, b]
                            A0.append([*metric.reshape(-1), val])
            A0 = np.array(A0, dtype=object)
            return dr, pivc, A0

        for axis in ((0, 1, None) if args.out else ()):
            V = (ambient[[0, 1, 2, 3+axis], :] if axis is not None
                 else np.vstack([ambient[:3, :], q]))
            dr, pivc, A0 = shared_equations(V, reverse=(axis is not None))
            if dr > 2:
                assert axis is not None
                tests.append(dict(TN_axis=axis, ambient_pivots=p, common_kernel_pivots=pivc,
                                  difference_rank=dr, outcome="rank difference exceeds two"))
                continue
            assert dr == 2 and A0 is not None
            rf, pv = rr(A0)
            if 16 in pv:
                metric_rank_bound = None
                outcome = "inconsistent linear core equations"
            else:
                assert len(pv) == 15 and not anynz(A0[:, 16:])
                free = next(j for j in range(16) if j not in pv)
                vec = zeros(16, 1)
                vec[free, 0] = one
                for j, p0 in enumerate(pv):
                    vec[p0, 0] = -rf[j, free]
                pivot = rr(vec.reshape(4, 4))[1]
                metric_rank_bound = len(pivot)
                assert metric_rank_bound == 1 and not anynz(A0[:, :16] @ vec)
                outcome = "only singular rank-at-most-one inverse metrics"
            result = dict(TN_axis=axis, ambient_pivots=p, common_kernel_pivots=pivc,
                          difference_rank=dr, metric_system_pivots=pv,
                          metric_rank_upper_bound=metric_rank_bound, outcome=outcome)
            if axis is None:
                assert dr == 2 and pv == list(range(17))
                pin["pinned_three_lift_variables_generic_gate"] = result
            else:
                tests.append(result)
        records.append(dict(graph_factor=c["graph_factor"], anchors=tests, conditional_TN_line=pin, exact_ambient_cut=cut))
        if drop_atlas:
            line = drop_atlas["cases"][case_index]
            assert line["graph_factor"] == c["graph_factor"]
            coeffs = line["low_difference_line"]["L_coefficients_x2_x3_x4"]

            def from_atlas(vals):
                ans = zero
                for v in vals:
                    ans = ans * el(u + s.I) + el(s.sympify(v))
                return ans

            scale, gamma, delta = map(from_atlas, coeffs)
            assert scale == one
            C3 = ambient[:3, :].copy()
            C3[2, :] += ambient[3, :] * gamma + ambient[4, :] * delta
            dr, ip, A0 = shared_equations(C3, reverse=True)
            assert dr == 2 and len(ip) == 5
            _, piv3 = rr(A0)
            assert len(piv3) == 8 and piv3[-1] < 9
            assert not anynz(A0[:, 9:])
            kernel3, _ = null(A0[:, :9])
            assert kernel3.shape == (9, 1)
            assert len(rr(kernel3.reshape(3,3))[1]) == 1
            drop_results.append(dict(graph_factor=c["graph_factor"], fixed_subspace_dimension=3,
                                    fixed_middle_TN_shift=[ser(gamma),ser(delta)],
                                    reversed_common_dimension=9-len(ip), reversed_difference_rank=dr,
                                    metric_coefficient_rank=8, affine_rhs_zero=True,
                                    three_space_metric_generator=serA(kernel3.reshape(3,3)),
                                    inherited_three_space_metric_rank_upper_bound=1,
                                    nonsingular_four_metric_three_space_rank_floor=2))

        if args.dependent_tn_out:
            from p05_doublet_carrier_rank4_pure_outer_dependent_tn_no import certificate
            dependent_results.append(certificate(f,L_a,gram_a,el,rr,conj,zeros,one,zero,ser,Q,u))

        if (args.pinned_rational_out and f.degree() == 1) or (args.pinned_quadratic_out and f.degree() == 2):
            from p05_doublet_carrier_rank4_pure_outer_pinned_no import certificate
            dest = rational_results if f.degree() == 1 else quadratic_results
            dest.append(certificate(f,ambient,L_a,gram_a,T0,shared_equations,
                                    el,rr,null,conj,zeros,one,zero,anynz,ser))

    receipt = dict(schema="p05-full-visible-four-pure-outer-anchors-and-TN-line-v1",
                   generic_core_sha256=prior, aligned_sha256=ah, pure_outer_atlas_sha256=th,
                   coframe_sha256=gh, cross_arrays_sha256=rh, source=refs,
                   cases=records, scope="two canonical TN-axis lifts excluded in each graph fibre; rank-two ambient difference factored exactly, with a pivot-independent hyperplane rank-cut test; the independent-TN rank-two difference branch pins a line")
    if args.out:
        data = (json.dumps(receipt, indent=2) + "\n").encode()
        args.out.write_bytes(data)
        print(sha256(data).hexdigest())
    if drop_atlas:
        drop = dict(schema="p05-full-visible-four-pure-outer-core-drop-line-excluded-v1",
                    cut_atlas_sha256=drop_hash, ambient_factor_sha256=drop_atlas["exact_ambient_factor_sha256"],
                    cases=drop_results,
                    scope="entire unreversed low-difference line, including both distinguished points, in every pure-outer graph fibre; not the metric-exception loci off that line")
        data = (json.dumps(drop, indent=2) + "\n").encode()
        args.drop_line_out.write_bytes(data)
        print(sha256(data).hexdigest())

    if args.dependent_tn_out:
        dep = dict(schema="p05-full-visible-four-pure-outer-dependent-TN-excluded-v1",
                   independent_and_ambient_factor_sha256="f2290a2fa50c4a5357208f063010338c6a1e2ee98137681e9dfc35dc1ed33cae",
                   off_line_rank_atlas_sha256="2a26db431c279bb9a6072e6c3df34ecfad5b1636329abcc3983b985d9f6d75fa",
                   cases=dependent_results,
                   scope="dependent TN outer responses in the pure-outer chart off the low-difference line; all three shifts")
        data = (json.dumps(dep, indent=2) + "\n").encode()
        args.dependent_tn_out.write_bytes(data)
        print(sha256(data).hexdigest())

    if args.pinned_rational_out:
        assert len(rational_results) == 2
        rational =dict(schema="p05-full-visible-four-pure-outer-pinned-rational-excluded-v1",
                       anchors_sha256="f2290a2fa50c4a5357208f063010338c6a1e2ee98137681e9dfc35dc1ed33cae",
                       drop_lines_sha256="e2d1a1f12c106eab5da23912f63ec34b4421c074dc982017869f410daa940f84",
                       dependent_TN_sha256="96c36d79c3a935f8277c1ad487fe893377622c24a89d1ccf96b33546b698b8f9",
                       cases=rational_results,
                       scope="all lift shifts on the pinned independent TN line at each rational pure-outer graph point; together with the dependent and drop-line results this closes just those two fibres")
        data = (json.dumps(rational, indent=2) + "\n").encode()
        args.pinned_rational_out.write_bytes(data)
        print(sha256(data).hexdigest())

    if args.pinned_quadratic_out:
        assert len(quadratic_results) == 1
        quadratic=dict(schema="p05-full-visible-four-pure-outer-pinned-quadratic-excluded-v1",
                       anchors_sha256="f2290a2fa50c4a5357208f063010338c6a1e2ee98137681e9dfc35dc1ed33cae",
                       drop_lines_sha256="e2d1a1f12c106eab5da23912f63ec34b4421c074dc982017869f410daa940f84",
                       dependent_TN_sha256="96c36d79c3a935f8277c1ad487fe893377622c24a89d1ccf96b33546b698b8f9",
                       cases=quadratic_results,
                       scope="all shifts on the pinned independent TN line at both real quadratic pure-outer graph roots; together with the other exclusions this closes those two fibres")
        data = (json.dumps(quadratic, indent=2) + "\n").encode()
        args.pinned_quadratic_out.write_bytes(data)
        print(sha256(data).hexdigest())



if __name__ == "__main__":
    main()
