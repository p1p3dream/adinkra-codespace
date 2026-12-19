"""Fourth jet in the old detector, sharp rank 149 with one mixed minor."""
from hashlib import sha256
import json

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_cut import AUTO
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import (
    Jet, arr, constants, det, inverse, line, rr, value,
)
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import normal_points
from p05_doublet_carrier_rank4_left_projection import (
    DEG, J, P, ROOT, ROWS, X, Y, convert, frames, labels, pivot_minor,
    profile_pivot_units, run_module,
)

AXIS_RECEIPT = ("p05_doublet_carrier_rank4_projection_axis_divisor-20261202.json",
                "87029d669cd219359da3fff4e27ee6d93e589f9d849da60030409ade4d3a848d")
H_RECEIPT = ("p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.json",
             "242c5e6596a36df674ab19f33eb0229a5b6d2f6cbb6791b28900f01851ce465f")
X_LEFT = (1, 12, 9, 2)
Y_H = (1, 6, 1, 4)
MIXED = (1, 2, 5, 7)


def archive(ref):
    name, digest = ref
    data = (ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(data).hexdigest() == digest
    return json.loads(data)


def square_minor(columns):
    rows, _ = pivot_minor(columns.T)
    assert len(rows) == columns.shape[1]
    square = columns[rows, :]
    indices, value0 = pivot_minor(square)
    assert indices == list(range(len(rows))) and value0
    return dict(rows_one_based=[v+1 for v in rows], determinant_mod_13=value0,
                square_sha256=sha256(square.astype("<i8").tobytes()).hexdigest())


def jets(R, words):
    """Compute the actual right axis section through the required four jets."""
    joint = J.applyfunc(convert)
    pf = [[f.applyfunc(convert) for f in side] for side in frames]
    n = [s.Matrix(X_LEFT),s.Matrix([1,*Y[:3]])]
    polys = []
    for k in range(2):
        M = s.Matrix.hstack(*[joint[4*k:4*k+4,4*j:4*j+4]*pf[i][j]*n[i]
                              for i in range(2) for j in range(2)])
        polys.append(s.Poly(M.det(method="domain-ge"), *Y[:3], modulus=P))
    b0,b1 = [tuple(int(poly.coeff_monomial(Y[0]**k)) % P
                    for k in (2,1,0)) for poly in polys]
    (a,b,c),(d,e,f) = b0,b1
    l1,l0 = (a*e-d*b)%P,(a*f-d*c)%P
    assert a and l1 and (l0*l0-l1*(b*f-e*c))%P == 0
    base = -l0*pow(l1,-1,P)%P
    point = dict(zip(Y[:3],(base,0,0)))
    tang = s.Matrix([[int(f0.diff(v).eval(point))%P for v in Y[:2]] for f0 in polys])
    d0 = int(tang.det())%P
    assert d0
    inv = np.array(tang.adjugate().tolist(),dtype=np.int64)*pow(d0,-1,P)%P
    jet = [np.array([base,0,0,0]),np.zeros(4,dtype=np.int64),np.array([0,1,0,0])]
    one = np.array([1,0,0,0])

    def mul(a0,b0):
        return np.convolve(a0,b0)[:4]%P

    def mono(ex, js):
        out = one
        for u,k in zip(js,ex):
            for _ in range(k):
                out = mul(out,u)
        return out

    def resid(f0):
        return sum((int(k)*mono(e0,jet) for e0,k in f0.terms()),
                   np.zeros(4,dtype=np.int64))%P

    for k in range(1,4):
        correction = -inv@np.array([resid(p0)[k] for p0 in polys])%P
        jet[0][k],jet[1][k] = correction
    assert all(not np.any(resid(f0)) for f0 in polys)
    E = np.stack([mono(w,jet+[one]) for w in words],axis=1)
    assert len(pivot_minor(E)[0]) == 4
    grad = [int(R.diff(u).eval(dict(zip(X,X_LEFT[1:]))))%P for u in X]
    assert any(grad)
    return E, dict(axis_right_normal=[1,base,0,0], axis_profile_quadratics=[b0,b1],
                   axis_coefficient_a=a, axis_linear_eliminant=l1,
                   right_profile_jacobian_mod_13=d0, left_R_gradient=grad,
                   right_axis_series_mod_t4=[v.tolist() for v in jet])


def rank_and_minors(R):
    base,old_labels,M = run_module(X_LEFT)
    _,mixed_labels,Z = run_module(X_LEFT,(MIXED,))
    pivot,_ = pivot_minor(M)
    assert len(pivot) == 148
    E, axis = jets(R,base)
    assert not np.any(E@M%P)
    mixed0 = mixed_labels.index((1,(0,0,0,1)))
    col0 = Z[:,mixed0]
    nonzero = E@col0%P
    assert not np.any(nonzero[:3]) and nonzero[3]
    allcols=np.column_stack((M[:,pivot],col0))
    cert = square_minor(allcols)
    def label(spec,rows):
        (i,e)=spec
        return dict(generator=list(labels(rows))[i-1], exponent_y1_y2_y3_y0=e)
    cert["columns"]=[label(old_labels[i],ROWS) for i in pivot]+[label(mixed_labels[mixed0],(MIXED,))]
    return dict(
        pure_axis=axis, left_profile_pivots=profile_pivot_units(X_LEFT),
        old_degree_slice_rank=148,
        old_cokernel_jet_order=4,
        mixed_column_three_jet_and_new_direction=nonzero.tolist(),
        enlarged_degree_slice_rank=149,
        enlarged_rank_minor=cert,
    )


def spec(M):
    a,b,d=rr(value(M))[1]
    assert len(a)==3
    return a,b,next(j for j in range(4) if j not in b)


def h_derivatives(source):
    c=constants(P)
    norm=arr([[Jet(1)]+[Jet(v,np.eye(4,dtype=np.int64)[k] if side==source else None)
                       for k,v in enumerate(z[1:])]
              for side,z in enumerate((X_LEFT,Y_H))])
    j,pf=c["join"],c["profiles"]
    M=[arr([(j[4*k:4*k+4,4*t:4*t+4]@pf[i][t]%P)@norm[i]
             for i in range(2) for t in range(2)]).T for k in range(2)]
    hp=[spec(m.T) for m in M]
    hpiv=[line(m.T,b) for m,b in zip(M,hp)]
    h=[u[0] for u in hpiv]
    e=arr([list(h[0])+[Jet(0)]*4,[Jet(0)]*4+list(h[1])])@j
    G,rhs=[],[]
    for i,order in enumerate(((0,1),(1,0))):
        tab=np.concatenate([e[:,4*t:4*t+4]@pf[i][t] for t in order])
        G.append(tab[:,:2])
        z=arr([[Jet(0)]*2,[Jet(0)]*2])
        z[i]=arr([Jet(1),-norm[i,2]/norm[i,3]])
        rhs.extend((np.outer(tab[:,2],h[i]),
                    -np.concatenate([z@c["corr"][i][t] for t in order])))
    inv,dp=inverse(np.column_stack(G))
    outs=[]
    for k,w in enumerate(rhs):
        Q=inv@w
        O=G[0]@Q[:2]
        if k<2:
            O=w-O
        outs.append((np.column_stack((O[:2],O[2:]))@c["right"]).flatten())
    S=np.column_stack(outs)
    ss=spec(S)
    w,d=line(S,ss)
    eq=[det(m) for m in M]+[det(S),w[0]*w[1]-w[2]*w[3]]
    assert all(v.a==0 for v in eq)
    slot=[rr(np.column_stack([pf[i][k]@value(norm)[i] for i in range(2)]))[1] for k in range(2)]
    assert all(len(p[1])==2 for p in slot)
    assert len(rr(np.column_stack((np.array(AUTO.tolist(),dtype=np.int64)@X_LEFT,Y_H)))[1][1])==2
    wv=value(w).tolist()
    p=wv[0]*wv[1]%P
    alpha=pow(p,-1,P)
    return np.array([v.b[:3] for v in eq])%P,dict(response_pivots=hp,
        response_pivot_values=[z[1].a for z in hpiv],scale_pivots=ss,
        joined_graph_determinant=dp.a,scale_pivot_value=d.a,scale_line=wv,
        normalized_scale_multiplier_square=alpha,physical_slot_minors=slot)


def h_component(gradient, archive_h):
    normals = [tuple(n) for n in normal_points()]
    coord = [normals.index(X_LEFT),normals.index(Y_H)]
    assert coord in archive_h["nonzero_H_product_normal_indices"]
    a,info=h_derivatives(0)
    b,_=h_derivatives(1)
    hb=rr(b)[1]
    assert len(hb[1])==3
    jac=np.vstack((np.column_stack((a,b)),[*gradient,0,0,0]))
    _,hc=rr(jac)
    assert len(hc[1])==5
    return dict(archived_indices=coord, right_normal=Y_H, **info,
        H_right_differential_minor=hb,joint_H_plus_R_jacobian=jac.tolist(),
        joint_H_plus_R_minor=hc,
        Hensel_free_coordinate="y3=4",
        scope="Smooth characteristic-zero H-and-R curve through this lifted point, not identified with the earlier second H witness component.")


def main():
    div=archive(AXIS_RECEIPT)
    R=s.Poly(s.sympify(div["monic_resultant_mod_13"].replace("^","**")),*X,modulus=P)
    assert not R.eval(dict(zip(X,X_LEFT[1:])))
    r=rank_and_minors(R)
    data=dict(
        axis_receipt_sha256=AXIS_RECEIPT[1],
        H_rational_archive_sha256=H_RECEIPT[1],
        split_prime=P,left_normal=X_LEFT,
        **r,
        H_curve=h_component(r["pure_axis"]["left_R_gradient"],archive(H_RECEIPT)),
    )
    print(json.dumps(data,indent=2))


if __name__=="__main__":
    main()
