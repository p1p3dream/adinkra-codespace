"""Exclude non-pure reciprocal lifts above the rank-one projected profile."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from p05_doublet_carrier_rank4_pure_outer_core_generic_no import I, P, det, mat, null, poly_at, rref
from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    ar, ah = read("p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json",
                  "233cb6ea4d3e543b2186c7203ef8386b51635f6c1c1160e95d9c27a681df0611")
    _, ph = read("p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.json",
                 "44ec8512a649636b909678f511936d7072047c379896902043b9353fe6cf3d0c")
    previous, nh = read("p05_doublet_carrier_rank4_aligned_reversal_nonpure_lift_no-20261202.json",
                 "d3558ac4a79b43534ebce2f356e5c5dff82cf0be29e2cb42afb25ca16618d7c8")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", ar["coframe_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json", ar["raw_probe_arrays_sha256"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    src, _, _, refs = bind()
    data, T, Bs = [], [], []
    for i, (d, child) in enumerate(zip(src, raw["individual"])):
        base = mf(16, 6, child["base_cross_probes"]).extract(list(range(14)), list(range(6)))
        B = [G * (da(K.extract(list(range(14)), list(range(2, 18)))) * d["Si"] * base).to_Matrix()
             for K in d["K"]]
        J = mf(14, 6, child["chiral_free_probes"])
        Z = [(mf(3, 14, a) * J).to_Matrix()
             for a in child["visible_invisible_factor_coefficients"]]
        Z = [Z[0][h, :].col_join(Z[1][h, :]) / w for h, w in enumerate((4, 2, 4))]
        assert Z[1][:, :2] == s.I/2*s.eye(2) and Z[1][:, 2:].is_zero_matrix
        assert B[1][4:12, 2:].is_zero_matrix
        D = [Z[1][:, :2].inv() * Z[h][:, 2:] for h in (0,2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h,a in zip((0,2),D)]
        for ch, M in zip((0,2),H):
            assert M[[0,1,2,3,12,13,14,15], :].is_zero_matrix
            assert Z[ch][:, :2].is_zero_matrix and B[ch][4:12, :2].is_zero_matrix
        T.append([M[6:12,:] for M in H])
        data.append(([mat(M,I) for M in B], [mat(M,I) for M in D]))
        Bs.append(B)
    assert T[0][0] == T[1][1] and T[0][1] == T[1][0]
    assert T[0][0].row_join(T[0][1]).rank()==6
    N, p0 = null(mat(T[0][0].row_join(T[0][1]),I))
    assert len(p0)==6
    assert s.isprime(P) and I**2 % P == P-1
    u,r = s.symbols("u r")
    by_chart={(j["graph_infinity"],j["slot_chart"]):j["profile_zero_ideal"] for j in previous["cases"]}
    p0,p1=map(s.sympify,by_chart[False,"interior"])
    finite=s.Poly(s.resultant(p0,s.cancel(p1/r),r),u,domain=s.QQ_I).monic()
    split = lambda g:s.Poly.from_list(list(map(s.sympify,g)),u,domain=s.QQ_I)
    assert finite==split(ar["pure_outer_slice_lift_cases"][0]["graph_factor"])
    for chart, n in (("first_axis",1),("second_axis",2)):
        f0,=map(s.sympify,by_chart[False,chart])
        assert s.Poly(f0,u,domain=s.QQ_I).monic()==split(ar["pure_outer_slice_lift_cases"][n]["graph_factor"])
    assert all(by_chart[True,c]==["1"] for c in ("interior","first_axis","second_axis"))
    cases = []
    for c,u0 in zip(ar["pure_outer_slice_lift_cases"],(398,831,324)):
        f=s.Poly.from_list(list(map(s.sympify,c["graph_factor"])),u,domain=s.QQ_I)
        assert f.is_irreducible and poly_at(c["graph_factor"],u0,I)==0
        # The archived slot frames really give the four solutions of the
        # projected profile condition, not just solutions of a modular fit.
        raw_amp = s.Matrix([[split(v).as_expr() for v in row] for row in c["outer_amplitude_frame"]])
        j = next(j for j in range(2) if any(raw_amp[j,:2]))
        a0,b0=raw_amp[j,0],raw_amp[j,1]
        e0=s.Matrix([[a0,b0,0,0],[0,0,b0,a0]])
        g_exact=s.Matrix([[1,u]])
        F0=s.zeros(4,16)
        for k,start,line in zip(range(4),(0,2,12,14),(g_exact,g_exact*mu,g_exact,g_exact*mu)):
            F0[k,start:start+2]=line
        E0=e0*F0
        rem=lambda z:s.Poly(z,u,domain=s.QQ_I).rem(f).as_expr()
        assert (b0*E0[0,:]*Bs[0][0][:,:2]-a0*E0[1,:]*Bs[0][2][:,:2]).applyfunc(rem).is_zero_matrix
        assert (a0*E0[0,:]*Bs[1][0][:,:2]-b0*E0[1,:]*Bs[1][2][:,:2]).applyfunc(rem).is_zero_matrix
        g0=np.array([1,u0],dtype=np.int64)
        g1=g0@mat(mu,I)%P
        F=np.zeros((4,16),dtype=np.int64)
        for j,k,z in zip(range(4),(0,2,12,14),(g0,g1,g0,g1)):
            F[j,k:k+2]=z
        amps=np.array([[poly_at(v,u0,I) for v in row] for row in c["outer_amplitude_frame"]],dtype=np.int64)
        slot=next(v[:2] for v in amps if np.any(v[:2]))
        Eamp=np.array([[*slot,0,0],[0,0,*slot[::-1]]],dtype=np.int64)
        assert len(rref(np.vstack([amps,Eamp]))[1])==2
        E=Eamp@F%P
        R=E@data[0][0][1][:,2:]%P
        assert not np.any((E@data[1][0][1][:,2:]-R[::-1,:])%P)
        NR,piv=null(R)
        assert len(piv)==2
        inject=[]
        for _,D in data:
            A=np.hstack([M@NR%P for M in D])
            cols=rref(A)[1]
            assert len(cols)==2
            k=det(A[:,cols])
            assert k
            inject.append(dict(columns=cols, minor=k))
        signed=[]
        for sig in (1,-1):
            h=(R[0,:]+sig*R[1,:])%P
            k=det(np.vstack([h@N[:4,:],h@N[4:,:]])%P)
            assert k
            signed.append(dict(sign=sig,TN_dual_minor=k))

        expansion=[]
        for a in range(2):
            axis=2*a+(0 if Eamp[a,2*a+1] else 1)
            w=F[axis,:]
            ds,bs,which=[],[],[]
            for i,(B,D) in enumerate(data):
                j,t=next((j,t) for t in range(2) for j in range(2) if Eamp[j,2*t+i])
                alpha=int(Eamp[j,2*t+i])
                beta=(E[j,:]@B[2*t][:,:2])*pow(alpha,-1,P)%P
                for h in range(2):
                    assert not np.any((E@B[2*h][:,:2]-np.outer(Eamp[:,2*h+i],beta))%P)
                shift=(w@B[2*a][:,:2]-int(axis==2*a+i)*beta)%P
                assert np.any(shift)
                which.append(dict(beta_readout=[j,t], nonzero_component=int(np.flatnonzero(shift)[0])))
                ds.append([shift@V@NR%P for V in D])
                bs.append(w@B[1][:,2:]@NR%P)
            M=np.zeros((8,5),dtype=np.int64)
            for j in range(2):
                for k in range(2):
                    z=4*j+2*k
                    M[z:z+2,-1]=Eamp[k,2*(1-j)+1]*bs[1]-Eamp[k,2*j]*bs[0]
                    if k==0:
                        M[z:z+2,1]=-ds[0][j]
                        M[z:z+2,2]=-ds[1][1-j]
                    else:
                        M[z:z+2,0]=ds[0][j]
                        M[z:z+2,3]=ds[1][1-j]
            rows=rref(M.T)[1]
            assert len(rows)==5
            d0=det(M[rows,:]%P)
            assert d0
            expansion.append(dict(expanding_physical_slot=a, transverse_axis=axis,
                                  slope_normalizations=which, probe_rows=rows, minor=d0))
        cases.append(dict(graph_factor=c["graph_factor"], graph_image=u0,
                          no_expansion_invisible_injection=inject,
                          no_expansion_signed_TN_tests=signed, expansion_tests=expansion))
    receipt=dict(schema="p05-full-visible-four-reciprocal-pure-profile-nonpure-lifts-no-v1",
                 pure_projected_atlas_sha256=ah, slot_split_sha256=ph, reciprocal_nonpure_profile_sha256=nh,
                 coframe_sha256=gh, literal_cross_sha256=rh, source=refs,
                 split_prime=P, i_image=I, cases=cases,
                 scope="all reciprocal rank-one projected profiles with at least one non-pure full slice; includes all transverse expansions and both projective slot axes")
    data=(json.dumps(receipt,indent=2)+"\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=="__main__":
    main()
