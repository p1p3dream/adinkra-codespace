"""Shared TN-middle radical obstruction with dependent outer responses."""
import numpy as np

from p05_doublet_carrier_rank4_pure_outer_core_generic_no import I, P, det, rref
from p05_doublet_gauge_spin32 import s


def fit_matrices(L, grams, q, bq, rr, zeros, one, iszero):
    """Necessary equations, relaxing the two multipliers times each shift independently."""
    R = L[0][5:7, 1:]
    cols = rr(R)[1]
    assert len(cols) == 2
    identity = zeros(2, 2)
    identity[0, 0] = identity[1, 1] = one
    inv0, piv = rr(np.column_stack([R[:, cols].T, identity]))
    assert piv == [0, 1]

    def coord(row):
        return row[cols] @ inv0[:, 2:].T

    v = [bq @ L[0][5*a+3:5*a+5, 1:] for a in (0, 2)]
    # Use probe-plane coordinates to also normalize in modular arithmetic.
    raw = [coord(w) for w in v]
    h = next(w for w in raw if any(not iszero(t) for t in w))
    assert len(rr(np.vstack(raw))[1]) == 1
    ell = np.array([-h[1], h[0]], dtype=h.dtype)
    comp = 0 if iszero(bq[0]) else 1
    ret = []
    for i, G in enumerate(grams):
        A = zeros(6, 6)
        for j, a in enumerate((0, 2)):
            off = 5*a
            A[3*j:3*j+3, 0] = L[i][off:off+3, 0]
            e = coord(L[i][off+3+comp, 1:]) @ ell
            for t in range(3):
                A[3*j+t, 1] = coord(L[i][off+t, 1:]) @ ell
                A[3*j+t, 2+t] = e
            A[3*j:3*j+3, 5] = q @ G[8:10, off:off+3]
        ret.append(A)
    return ret


def certificate(f, L, grams, el, rr, conj, zeros, one, zero, ser, ground, u):
    """Exact graph-field classification, intrinsic to the two TN lift dimensions."""
    R = L[0][5:7, 1:]
    ps = rr(R)[1]
    assert len(ps) == 2
    A, B = L[0][3:5, 1:][:, ps], L[0][13:15, 1:][:, ps]

    def d(a,b):
        return a[0]*b[1]-a[1]*b[0]

    coeff = [d(A[0],B[0]),d(A[0],B[1])+d(A[1],B[0]),d(A[1],B[1])]
    lead = next(c for c in reversed(coeff) if not c.is_zero)
    coeff = [c/lead for c in coeff]
    assert list(conj(np.array(coeff, dtype=object))) == coeff
    assert eq_arrays(L[0][3:5, 1:], L[1][13:15, 1:])
    assert eq_arrays(L[0][13:15, 1:], L[1][3:5, 1:])
    BL = [conj(M) for M in L]
    outcome = dict(graph_factor=list(map(str,f.all_coeffs())),
                   real_projective_TN_quadratic_ascending=list(map(ser,coeff)))
    if f.degree() == 1:
        if coeff[2].is_zero:
            assert not coeff[1].is_zero
            lines = [(one, -coeff[0]/coeff[1]), (zero, one)]
        else:
            assert coeff[0].is_zero and not coeff[1].is_zero
            lines = [(one, zero), (one, -coeff[1]/coeff[2])]
        certs = []
        for q0 in lines:
            q = np.array(q0, dtype=object)
            Ms = fit_matrices(BL, grams, q, q, rr, zeros, one, lambda z:z.is_zero)
            rs = [(len(rr(M[:,:5])[1]), len(rr(M)[1])) for M in Ms]
            assert all(r0 < r1 for r0, r1 in rs)
            certs.append(dict(TN_projective_line=list(map(ser,q0)), coefficient_augmented_ranks=rs))
        outcome["rational_graph_tn_tests"] = certs
    else:
        def restore(z):
            return s.Poly.from_list([ground.to_sympy(a) for a in z.to_list()] or [0],u).as_expr()

        z=s.symbols("z")
        g = sum(restore(v)*z**j for j,v in enumerate(coeff))
        norm = s.Poly(s.resultant(f.as_expr(), g, u), z, domain=ground).monic()
        assert norm.degree() == 4 and norm.is_irreducible
        assert not coeff[2].is_zero
        assert s.isprime(P) and I**2%P==P-1
        u0, q0 = 398, 767

        def reduce(v):
            ans = 0
            for c in v.to_list():
                rat = lambda x:int(x.numerator)*pow(int(x.denominator),-1,P)%P
                ans = (ans*u0+rat(c.x)+I*rat(c.y))%P
            return ans

        assert reduce(el(u)) == u0
        assert sum(reduce(c)*q0**j for j,c in enumerate(coeff))%P==0
        q1 = (-reduce(coeff[1]) - q0) % P
        assert q0 != q1 and sum(reduce(c)*q1**j for j,c in enumerate(coeff))%P==0
        mod = lambda A:np.vectorize(reduce,otypes=[np.int64])(A)
        certs = []
        for bq in (q0,q1):
            Ms = fit_matrices([mod(a) for a in BL],[mod(a) for a in grams],
                              np.array([1,q0], dtype=np.int64),np.array([1,bq], dtype=np.int64),
                              rref,lambda n,m:np.zeros((n,m),dtype=np.int64),1,lambda a:a%P==0)
            minors = [det(m%P) for m in Ms]
            assert all(m != 0 for m in minors)
            certs.append(dict(conjugate_TN_parameter_image=bq, determinants_mod_prime=minors))
        outcome.update(dict(norm_degree=4, norm_irreducible=True, split_prime=P, i_image=I,
                            graph_image=u0, TN_parameter_image=q0, conjugate_charts=certs))
    return outcome


def eq_arrays(A,B):
    return all(x.is_zero for x in (A-B).flat)
