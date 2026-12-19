"""Exclude the reciprocal lift when the projected graph-plus-middle profile has rank two."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    signed, sh = read("p05_doublet_carrier_rank4_aligned_reversal_probe-20261202.json",
                      "be1698ca27db881ad1810106cbb121d683f43c4d0fb2ad0e5d236a8dbe321c1a")
    _, ah = read("p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.json",
                 "44ec8512a649636b909678f511936d7072047c379896902043b9353fe6cf3d0c")
    g, gh = read("p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json", signed["coframe_sha256"])
    raw, rh = read("p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json",
                   signed["literal_cross_sha256"])
    G = mf(16, 16, g["coframe_inverse"]).to_Matrix()
    mu = mf(2, 2, g["right_middle_change"]).to_Matrix()
    src, _, _, refs = bind()
    data = []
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
        GA = G * mf(16, 6, child["mismatch_adjoint_join"]).to_Matrix()
        for j, start in enumerate((2*i, 4, 12+2*i)):
            want = s.zeros(16,2)
            want[start:start+2,:] = mu if i == 1 and j == 1 else s.eye(2)
            assert GA[:,2*j:2*j+2] == want
        D = [Z[1][:, :2].inv() * Z[h][:, 2:] for h in (0,2)]
        H = [B[h][:, 2:] - B[1][:, :2] * a for h,a in zip((0,2),D)]
        for ch, M in zip((0,2),H):
            assert M[[0,1,2,3,12,13,14,15], :].is_zero_matrix
            assert Z[ch][:, :2].is_zero_matrix
            keep = range(4) if ch == 0 else range(12,16)
            assert B[ch][[j for j in range(16) if j not in keep], :2].is_zero_matrix
        data.append((B,D,H))
    B0,D0,H0 = data[0]
    B1,D1,H1 = data[1]
    assert H0[0][6:12,:] == H1[1][6:12,:] and H0[1][6:12,:] == H1[0][6:12,:]
    u,r = s.symbols("u r")
    sr,sl,fl,fr = s.symbols("s_right s_left f_left f_right")

    def basis(z, variables):
        p = [s.expand(v) for v in z]
        if variables:
            return [v.as_expr() for v in s.groebner(p,*variables,domain=s.QQ_I).polys]
        return [s.S.One] if any(p) else []

    cases = []
    for gi in (False,True):
        g0 = s.Matrix([[0,1]] if gi else [[1,u]])
        F=s.zeros(4,16)
        for j,k,w in zip(range(4),(0,2,12,14),(g0,g0*mu,g0,g0*mu)):
            F[j,k:k+2]=w
        for chart in ("interior","first_axis","second_axis"):
            a,b = {"interior":(1,r),"first_axis":(1,0),"second_axis":(0,1)}[chart]
            A=s.Matrix([[a,b,0,0],[0,0,b,a]])
            E=A*F
            R=(E*B0[1][:,2:]).applyfunc(s.expand)
            V=(E*B1[1][:,2:]).applyfunc(s.expand)
            assert R[0,:]==V[1,:] and R[1,:]==V[0,:]
            ol, dl=(E[0,:]*B0[0][:,:2]).applyfunc(s.expand),(E[1,:]*B0[2][:,:2]).applyfunc(s.expand)
            or_, dr=(E[0,:]*B1[0][:,:2]).applyfunc(s.expand),(E[1,:]*B1[2][:,:2]).applyfunc(s.expand)
            if chart=="interior":
                gl,gr,v=ol,or_/r,r*ol-dl
                e = [[[0,0],[0,-1]], [[0,0],[0,1/r]]]
            elif chart=="first_axis":
                gl,gr,v=ol,dr,dl
                e = [[[0,0],[0,1]], [[1,0],[0,0]]]
            else:
                gl,gr,v=dl,or_,ol
                e = [[[1,0],[0,0]], [[0,0],[0,1]]]

            amps = [[[a,0],[0,b]], [[b,0],[0,a]]]
            for i, (W,beta) in enumerate(((ol,dl),(or_,dr))):
                for j in range(2):
                    actual=s.zeros(2,2)
                    actual[j,:] = (W,beta)[j]
                    model=s.Matrix(amps[i][j])*(gl,gr)[i]+s.Matrix(e[i][j])*v
                    assert (actual-model).applyfunc(s.expand).is_zero_matrix
            variables = tuple([u] * (not gi) + [r] * (chart=="interior"))
            w = []
            for j in range(2):
                m = v*(D0[j]+D1[1-j])
                for ids in combinations(range(4),3):
                    w.append(R[:,list(ids)].col_join(m[:,list(ids)]).det(method="domain-ge"))
            support = basis(v,variables)
            assert basis(w,variables)==support
            pairs=[]
            for sig in (1,-1):
                pol=[]
                for j in range(2):
                    vals = [sl*e[0][j][k] - fl*amps[0][j][k]
                            - sr*e[1][1-j][k] + fr*amps[1][1-j][k] for k in range(2)]
                    pol.append(vals[1]+sig*vals[0])
                target = sr-sig*sl
                if chart=="interior":
                    combinations0 = (-r, sig)
                elif chart=="first_axis":
                    combinations0 = (0,-sig)
                else:
                    combinations0 = (-1,0)
                assert s.expand(sum(p*q for p,q in zip(pol,combinations0))-target)==0
                pairs.append(dict(sign=sig, multiples=list(map(str,combinations0))))
            cases.append(dict(graph_infinity=gi,slot_chart=chart,
                              residue_ideals_equal=True, profile_zero_ideal=list(map(str,support)),
                              reciprocal_inverse_slope_proofs=pairs))
    receipt = dict(schema="p05-full-visible-four-reciprocal-nonpure-profile-full-probe-excluded-v1",
                   signed_screen_sha256=sh, slot_split_atlas_sha256=ah, coframe_sha256=gh,
                   literal_cross_sha256=rh, source=refs, cases=cases,
                   scope="reciprocal E with rank-two graph-plus-middle profile on the projected plane; both signs, entire projective graph and slot atlas; not non-reversal or rank-one projected profiles")
    data = (json.dumps(receipt, indent=2)+"\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__=="__main__":
    main()
