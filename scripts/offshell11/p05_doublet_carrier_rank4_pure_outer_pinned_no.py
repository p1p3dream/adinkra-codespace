"""Exact mixed-channel minors at the pinned independent TN lines."""
from itertools import combinations

import numpy as np
from sympy.polys.groebnertools import groebner
from sympy.polys.rings import ring

from p05_doublet_gauge_spin32 import s


def certificate(f, ambient, maps, grams, pinned, shared_equations, el, rr, null, conj, zeros,
                one, zero, anynz, ser):
    assert f.degree() in (1, 2) and pinned.shape == (4, 1)
    q = zeros(5, 1)[:, 0]
    q[3:] = pinned[:2, 0]
    assert not q[3].is_zero  # t1 spans the TN quotient by q on this whole fibre
    qbar = conj(q)
    Lbar = [conj(M) for M in maps]

    # C(q_middle,.)=0 fixes the row of the inverse metric on q.
    forms = [q @ grams[i][5:10,5:10] - Lbar[i][5:10,0]*pinned[2+i,0] for i in range(2)]
    assert not anynz(forms[0] - forms[1])
    lam = forms[0]
    value = lam @ qbar
    assert not value.is_zero and conj(np.array([value], dtype=object))[0] == value
    eye = zeros(5, 5)
    for j in range(5):
        eye[j,j] = one
    E = eye - np.outer(conj(lam), q) / value
    Eb = conj(E)
    assert not anynz(E @ conj(lam))  # Hermitian orthogonalization

    if f.degree() == 1:
        K = s.QQ_I
        u0, ii = K.from_sympy(-f.nth(0)/f.nth(1)), K.from_sympy(s.I)
    else:
        assert s.discriminant(f.as_expr(), f.gen)>0
        u = s.CRootOf(f.as_expr(), 0)
        K = s.QQ.algebraic_field(u, s.I)
        u0, ii = K.from_sympy(u), K.from_sympy(s.I)
    R, x0, x1, x2, y0, y1, y2 = ring("x0,x1,x2,y0,y1,y2", K, order="grevlex")
    x, y = (x0,x1,x2), (y0,y1,y2)

    def elem(a):
        if f.degree() == 1:
            c = a.to_list()
            assert len(c) <= 1
            return R(c[0] if c else K.zero)
        z = K.zero
        for c in a.to_list():
            e = K.from_sympy(s.QQ_I.to_sympy(c).as_real_imag()[0])
            v = K.from_sympy(s.QQ_I.to_sympy(c).as_real_imag()[1])
            z = z*u0 + e + ii*v
        return R(z)

    def lift(A):
        return np.array([elem(a) for a in A.flat], dtype=object).reshape(A.shape)

    def transport(i, reverse_conjugation):
        E0, q0, L, vars_ = ((Eb,qbar,Lbar[i],y) if reverse_conjugation else (E,q,maps[i],x))
        probe_pair = np.vstack([q0 @ L[5*a:5*a+5,1:] for a in (0,2)])
        cols = rr(probe_pair)[1]
        assert len(cols)==2
        I0 = zeros(2,2)
        I0[0,0] = I0[1,1] = one
        inv,piv = rr(np.column_stack([probe_pair[:,cols], I0]))
        assert piv == [0,1]
        P = lift(inv[:,2:])
        F = lift(E0[:3,:])
        for j in range(3):
            F[j,:] += lift(E0[4,:])*vars_[j]
        blocks = []
        for a in range(3):
            L0=L[5*a:5*a+5,:]
            graph = E0[:3,:] @ L0[:,0]
            assert (E0[4,:] @ L0[:,0]).is_zero
            N, _ = null(graph.reshape(1,3))
            rows = []
            for r in N.T:
                w = lift(r) @ F
                ext = np.full(15,R.zero,dtype=object)
                ext[5*a:5*a+5]=w
                corr = -(w @ lift(L0[:,1:][:,cols])) @ P
                for k,b in enumerate((0,2)):
                    ext[5*b:5*b+5] += lift(q0)*corr[k]
                rows.append((ext,corr))
            blocks.append(rows)
        return blocks

    polynomials = []
    interactions = []

    def collect(C):
        n0 = len(polynomials)
        for j,k in combinations(range(len(C)),2):
            for l,m in combinations(range(len(C[0])),2):
                f0=C[j][l]*C[k][m]-C[j][m]*C[k][l]
                if f0:
                    polynomials.append(f0)
        return len(polynomials)-n0

    for i in (0,1):
        L,Rb=transport(i,False),transport(i,True)
        G=lift(grams[i])
        # X(q,q)=2*value and q is orthogonal to all three shifted rows.
        wq=elem(value/el(2))
        blocks = {}
        for a,b in ((0,1),(0,2),(1,0),(1,2),(2,0),(2,1)):
            blocks[a,b] = [[wq*(cx[0]*cy[0]+cx[1]*cy[1]) - zx@G@zy
                            for zy,cy in Rb[b]] for zx,cx in L[a]]
            if f.degree() == 1:
                interactions.append(dict(side=i,left_channel=a,right_channel=b,
                                         new_nonzero_minors=collect(blocks[a,b])))
        if f.degree() == 2:
            # A whole row (or column) cross block is still metric-free.
            for a in range(3):
                b,c = [j for j in range(3) if j != a]
                A = [p+q for p,q in zip(blocks[a,b],blocks[a,c])]
                B = blocks[b,a] + blocks[c,a]
                interactions.append(dict(side=i,fixed_channel=a,
                                         horizontal_nonzero_minors=collect(A),
                                         vertical_nonzero_minors=collect(B)))
    gb = groebner(polynomials,R)
    if f.degree() == 1:
        assert len(polynomials) == 4
        assert set(map(str,gb)) == {"x0","x1","y0","y1"}
    else:
        assert not any(v.rem(gb) for v in (x0,x1,y0,y1))

    # All possible hyperplanes now contain e0,e1,q. The image of the
    # q-orthogonalization changes e0/e1 only by q and so gives the same span.
    C3 = np.vstack([ambient[:2,:],q @ ambient])
    dr,piv,eq = shared_equations(C3, reverse=True)
    assert dr==2 and len(piv)==5
    rc, ra = len(rr(eq[:,:9])[1]),len(rr(eq)[1])
    assert (rc,ra)==(8,9)
    return dict(graph_factor=list(map(str, f.all_coeffs())),
                q_metric_half_nonzero=ser(value), all_three_shift_variables_present=True,
                cross_channel_interactions=interactions,
                metric_free_groebner_basis=([str(g0) for g0 in gb] if f.degree()==1 else None),
                **(dict(metric_free_basis_size=len(gb), pinned_slot_shifts=["x0","x1","y0","y1"]) if f.degree()==2 else {}),
                fixed_three_space_reversed_common_dimension=4,
                fixed_three_space_difference_rank=dr,
                fixed_three_space_metric_coefficient_rank=rc,
                fixed_three_space_metric_augmented_rank=ra)
