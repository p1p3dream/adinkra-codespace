"""Restrict both rank-one cores to the fixed slot lifts on the true difference-drop line."""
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
    ap.add_argument("--off-line-directions-out", type=Path)
    ap.add_argument("--outer-one-pinned-tn-out", type=Path)
    args = ap.parse_args()
    if not (args.out or args.off_line_directions_out or args.outer_one_pinned_tn_out):
        ap.error("specify --out or --off-line-directions-out")
    _, prior = read("p05_doublet_carrier_rank4_pure_outer_core_generic_no-20261202.json",
                    "d92dbd0ef3bea34be9d4ea410d22a2354131b7ef2140ff687419a9c0abb03096")
    _, cut_hash = read("p05_doublet_carrier_rank4_pure_outer_core_cut_atlas-20261202.json",
                       "2a26db431c279bb9a6072e6c3df34ecfad5b1636329abcc3983b985d9f6d75fa")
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
    records, directions, tn_restrictions = [], [], []
    anchors, anchor_hash = read("p05_doublet_carrier_rank4_pure_outer_core_anchors_no-20261202.json",
                               "f2290a2fa50c4a5357208f063010338c6a1e2ee98137681e9dfc35dc1ed33cae")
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
            for i, (B, H, D, beta) in enumerate(maps):
                blocks = []
                for j in range(3):
                    graph = zeros(V.shape[0], 1)
                    if j == 1:
                        graph[2, 0] = one
                        probes = V @ B[1][:, 2:]
                    else:
                        h = j // 2
                        graph[:2, 0] = amps[:, 2*h+i]
                        probes = V @ H[h]
                        probes[2, :] += beta @ D[h]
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
        if args.outer_one_pinned_tn_out:
            for i in range(2):
                probes=np.vstack([L_a[i][3:5,1:], L_a[i][13:15,1:]])
                AA,pv=null(probes.T)
                assert len(pv)==2
                L=AA.T;lb=conj(L)
                G=gram_a[i]
                assert not anynz(G[8:10,[3,4,13,14]])
                T=G[8:10,8:10]/el(2)
                ref=-G[np.ix_([3,4,13,14],[3,4,13,14])].copy()
                ref[:2,:2]+=T;ref[2:,2:]+=T
                R=L@ref@lb.T
                eyes=[]
                for j in range(4):
                    E=zeros(4,4); a,b=divmod(j,2);E[a,b]=E[a+2,b+2]=one
                    eyes.append((L@E@lb.T).reshape(4))
                M=np.array(eyes,dtype=object).T; joint=np.column_stack([M,R.reshape(4)])
                e,piv=rr(joint)
                assert len(rr(R)[1])==2 and piv==list(range(4))
                corr=e[:4,4].reshape(2,2)
                assert len(rr(corr)[1])==2
                encode=lambda val:list(map(str,map(Q.to_sympy,val.to_list())))
                det2=lambda m:m[0,0]*m[1,1]-m[0,1]*m[1,0]
                tn_restrictions.append(dict(graph_factor=c["graph_factor"],side=i,transfer_rank=len(piv),
                                            reference_det=encode(det2(R)),correction_det=encode(det2(corr))))
        if args.off_line_directions_out:
            pin=anchors["cases"][case_index]
            assert pin["graph_factor"] == c["graph_factor"]
            zv=[el(parse(z).as_expr()) for z in pin["conditional_TN_line"]["homogeneous_TN_coordinates"]]
            qs=[]
            for tensor in L_a:
                plane=tensor[5:7,1:]
                cols=rr(plane)[1]
                x,y=tensor[3:5,1:],tensor[13:15,1:]
                assert len(cols)==2 and len(rr(np.vstack([plane,x,y]))[1])==2
                x,y=x[:,cols],y[:,cols]
                det2=lambda v,w:v[0]*w[1]-v[1]*w[0]
                a,b,d=det2(x[0],y[0]),det2(x[0],y[1])+det2(x[1],y[0]),det2(x[1],y[1])
                assert not (b*b-el(4)*a*d).is_zero
                assert not (a*zv[0]**2+b*zv[0]*zv[1]+d*zv[1]**2).is_zero
                qs.append([a,b,d])
            assert all((qs[0][j]*qs[1][k]-qs[1][j]*qs[0][k]).is_zero for j,k in combinations(range(3),2))
            ser=lambda y:list(map(str,map(Q.to_sympy,y.to_list())))
            directions.append(dict(graph_factor=c["graph_factor"],dependent_quadratic=[ser(y) for y in qs[0]],
                                   independent_direction=[ser(y) for y in zv],number_of_distinct_TN_options=3))
        if not args.out:
            continue
        ids=[0,1,5,6,10,11]
        out=[]
        # Use rational graph coordinate u as an explicit extra variable.
        baseline_ranks=[]
        for i in (0,1):
            n=null(L_a[i][ids].T)[0]; assert n.shape==(6,3)
            def expr(v):
                r=0
                for coeff in v.to_list(): r=r*u+Q.to_sympy(coeff)
                return r
            gram=n.T @ gram_a[i][np.ix_(ids,ids)] @ conj(n)
            baseline_ranks.append(len(rr(gram)[1]))
            cs=[sum((np.outer(n[2*j+h],conj(n)[2*j+k])*ww for j,ww in enumerate([one,el(2),one])),zeros(3,3)) for h in range(2) for k in range(2)]
            from sympy.polys.rings import ring
            from sympy.polys.groebnertools import groebner
            R,*xx=ring("a,b,c,d,u",Q,order="lex")
            # Entries via exact polynomial arithmetic.
            m=[[sum((R.from_expr(expr(mat0[j,k]))*z for mat0,z in zip(cs,xx[:4])),R.zero)-R.from_expr(expr(gram[j,k])) for k in range(3)] for j in range(3)]
            out.extend(m[j][k]*m[l][h]-m[j][h]*m[l][k] for j,l in combinations(range(3),2) for k,h in combinations(range(3),2))
        basis=groebner([R.from_expr(f.as_expr())]+[y for y in out if y],R)
        a,b,cc,d=xx[:4]
        expected=([a,b*b,b*cc,cc*cc,d] if f.degree()==2 else [a,b*cc,d])
        assert basis==expected+[R.from_expr(f.as_expr())] and baseline_ranks==[1,1]
        records.append(dict(graph_factor=c["graph_factor"],fixed_block_core_minor_basis=list(map(str,expected)),
                            baseline_ranks=baseline_ranks))
    receipt=dict(cut_atlas_sha256=cut_hash, pure_outer_atlas_sha256=th,
                 coordinate_order="a,b,c,d row-major entries of fixed-slot compression of inverse metric / 4",
                 cases=records,scope="all lifts on the unreversed common-difference drop line only")
    data=(json.dumps(receipt,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(data)
        print(sha256(data).hexdigest())
    if args.outer_one_pinned_tn_out:
        data=(json.dumps(dict(pure_profile_atlas=th,cases=tn_restrictions,
               scope="equal-zero deviations; both slots of full physical outer projection active and physical generator responses independent"),indent=2)+"\n").encode()
        args.outer_one_pinned_tn_out.write_bytes(data)
        print(sha256(data).hexdigest())
    if args.off_line_directions_out:
        data=(json.dumps(dict(anchors_sha256=anchor_hash, cases=directions,
                   scope="necessary directions only on the rank-two-difference pure-outer chart; shifts and rank-one constraints untested"),indent=2)+"\n").encode()
        args.off_line_directions_out.write_bytes(data)
        print(sha256(data).hexdigest())


if __name__=="__main__":
    main()
