"""Exclude both rank-one cores on the plane of canonical signed lifts, independent of the outer probe plane."""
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
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    _,profile_hash=read("p05_doublet_carrier_rank4_aligned_outer_one_zero_profiles-20261202.json",
                        "610b8e5a799824ed49d9a4ab68c7d01621e81b8b86f48dd28b2d12b6f9ed5d86")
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
    records=[]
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
        middle = zeros(1, 16)
        middle[0, 4:6] = g0
        first=next(v[:2] for v in amps if any(not a.is_zero for a in v[:2]))
        for sign in (1,-1):
            l,r=first; ww=np.array([[l,r,el(sign)*r,el(sign)*l]],dtype=object)
            W=ww@frame; V=np.vstack([W,middle])
            h=W@conv(data[0][0][1][:,2:])
            assert not anynz(W@conv(data[1][0][1][:,2:])-h*el(sign))
            fits=[]; beta=[]
            assert len(rr(np.vstack([amps,ww]))[1])==2
            for i,(B,H,D,gram) in enumerate(data):
                a,b=ww[0,i],ww[0,2+i];hs=[conv(m) for m in H];ds=[conv(m) for m in D]
                j=0 if not a.is_zero else 1
                be=(W@conv(B[j*2][:,:2]))/(a if j==0 else b)
                assert all(not anynz(W@conv(B[2*k][:,:2])-be*g) for k,g in enumerate([a,b]))
                beta.append(be)
                M=[V@hm+np.vstack([zeros(1,4),be@dm]) for hm,dm in zip(hs,ds)]
                fits.append(M)
            M=np.vstack([np.column_stack([conv(hh)[6:12,:] for hh in data[0][1]]),np.column_stack([h,zeros(1,4)]),np.column_stack([zeros(1,4),h])])
            tar=-np.column_stack(fits[0])
            sol,piv=rr(np.column_stack([M.T,tar.T]),lead_cols=8)
            assert piv==list(range(8)) and not anynz(M.T @ sol[:,8:]-tar.T)
            V=V.copy();V[:,6:12]=sol[:,8:].T[:,:6]
            h_ind=next(i for i,val in enumerate(h[0]) if not val.is_zero)
            Ns=[]; grams2=[]
            assert len(rr(V)[1])==2
            assert all(not anynz(conv(data[1][1][1-j])[6:12,:]-conv(data[0][1][j])[6:12,:]) for j in (0,1))
            for i,(B,H,D,gram) in enumerate(data):
                outs=[V@conv(ha)+np.vstack([zeros(1,4),beta[i]@conv(da0)]) for ha,da0 in zip(H,D)]
                reads=[outs[0],V@conv(B[1][:,2:]),outs[1]]
                graph=[[ww[0,i],zero],[zero,one],[ww[0,2+i],zero]]
                bl=[]
                for g,o in zip(graph,reads):
                    k=o[:,h_ind:h_ind+1]/h[0,h_ind]
                    assert not anynz(o-k@h)
                    bl.append(np.column_stack([g,k]))
                N0,pv=null(np.vstack(bl).T);assert N0.shape==(6,4)
                Ns.append(N0)
                G0=np.block([[V@conv(T)@conj(V).T for T in row] for row in gram])
                grams2.append(N0.T@G0@conj(N0))
            from sympy.polys.rings import ring
            from sympy.polys.groebnertools import groebner
            R,*xx=ring('a,b,c,d,u',Q,order='lex')
            def expr(v):
                z=R.zero
                for coef in v.to_list():z=z*xx[-1]+R.domain.convert(coef)
                return z
            minors=[]
            for n,gm in zip(Ns,grams2):
                cs=[sum((np.outer(n[2*j+a0],conj(n)[2*j+b0])*wt for j,wt in enumerate([one,el(2),one])),zeros(4,4)) for a0 in range(2) for b0 in range(2)]
                mat0=[[sum((expr(c0[j,k])*v for c0,v in zip(cs,xx[:4])),R.zero)-expr(gm[j,k]) for k in range(4)] for j in range(4)]
                minors.extend(mat0[j][k]*mat0[a][b]-mat0[j][b]*mat0[a][k] for j,a in combinations(range(4),2) for k,b in combinations(range(4),2))
            gb=groebner([R.from_expr(f.as_expr())]+[z for z in minors if z],R)
            assert gb==[R.one]
            encode=lambda a:list(map(str,map(Q.to_sympy,a.to_list())))
            records.append(dict(graph_factor=c["graph_factor"],sign=sign,
                          canonical_TN_coordinates=[[encode(z) for z in row[6:12]] for row in V],
                          canonical_solve_rank=len(piv),restricted_kernel_dimensions=[k.shape[1] for k in Ns],
                          rank_one_equations=len(minors),nonzero_equations=sum(bool(z) for z in minors),
                          reduced_basis=["1"]))
    receipt=dict(profile_receipt=profile_hash,profile_frames=th,coframe=gh,raw=rh,source=refs,
                 scope="fixed c=0 full-visible aligned (1,1), outer rank one, equal zero deviations, signed collinear final branch",
                 metric_order="a,b,c,d unrestricted entries of inverse-metric compression divided by 4",
                 cases=records)
    out=(json.dumps(receipt,indent=2)+"\n").encode()
    args.out.write_bytes(out)
    print(sha256(out).hexdigest())

if __name__=="__main__":
    main()
