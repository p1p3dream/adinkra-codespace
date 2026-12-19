#!/usr/bin/env python3
"""Exact finite-jet regression for origin-invertible differential kinetic shears."""
from sympy import Matrix, Poly, diag, expand, eye, zeros

from check_component_kinetic_mixing_normal_form import adjoint, block, p, q


ORDER = 4


def truncate(a, order=ORDER):
    def entry(x):
        return expand(sum(c*p**i*q**j for (i,j),c in Poly(expand(x), p, q).terms()
                          if i+j <= order))
    return a.applyfunc(entry)


def homogeneous(a, order):
    return truncate(a, order)-truncate(a, order-1)


def inverse_jet(h):
    h0_inverse = homogeneous(h, 0).inv()
    values = [h0_inverse]
    for n in range(1, ORDER+1):
        coefficient = sum((homogeneous(h,k)*values[n-k] for k in range(1,n+1)),
                          zeros(*h.shape))
        values.append(truncate(-h0_inverse*coefficient))
    out = sum(values, zeros(*h.shape))
    assert truncate(h*out) == eye(h.rows)
    assert truncate(out*h) == eye(h.rows)
    assert truncate(h*h0_inverse) != eye(h.rows)
    return out


def check():
    j = Matrix([[0,1],[-1,0]])
    c = Matrix([[-q,p,0],[0,0,p]])
    gauge = Matrix([p,q,0,0,0])
    k2 = c.T*c
    e1 = diag(0,0,p)
    forms = [
        (1, diag(2,-1)+p*j+q**2*Matrix([[1,2],[2,1]]), k2+p**2*k2),
        (-1, j+p*diag(2,1)+q*Matrix([[0,1],[1,0]])+q**2*j, e1+q*k2),
    ]
    inverses = []
    for epsilon,h,physical in forms:
        assert adjoint(h) == epsilon*h
        hinv = inverse_jet(h)
        inverses.append(hinv)
        s = truncate(hinv*c)
        assert homogeneous(s,0) == zeros(*s.shape)
        assert homogeneous(s,1) == homogeneous(h,0).inv()*c
        cross = epsilon*adjoint(c)
        kinetic = block(truncate(physical+cross*s),cross,c,h)
        t = block(eye(3),zeros(3,2),s,eye(2))
        ti = block(eye(3),zeros(3,2),-s,eye(2))
        assert truncate(kinetic-epsilon*adjoint(kinetic)) == zeros(5)
        assert truncate(t*ti) == eye(5)
        assert truncate(t*gauge) == gauge
        assert truncate(kinetic*gauge) == zeros(5,1)
        assert truncate(adjoint(ti)*kinetic*ti-diag(physical,h)) == zeros(5)
        if epsilon == -1:
            assert truncate(kinetic[:3,:3]-adjoint(c)*s-physical) != zeros(3)

    # Leading action-cross orders with nonconstant inverses. The unused kinetic
    # coefficients are deliberately nonzero; the first jet still uses H(0).
    l = Matrix([[1,p],[0,q],[1,2]])
    r = Matrix([[1,p],[0,q],[1,2]])
    m_f = truncate(-inverses[0]*adjoint(l)*forms[1][2])
    m_b = truncate(inverses[1]*adjoint(r)*forms[0][2])
    assert truncate(m_f,0) == zeros(2,3)
    assert truncate(m_f,1) == -homogeneous(forms[0][1],0).inv()*homogeneous(l,0).T*e1
    assert truncate(m_b,1) == zeros(2,3)
    assert truncate(m_b,2) == homogeneous(forms[1][1],0).inv()*homogeneous(r,0).T*k2
    print("Exact variable-H parity, inverse, gauge, shear and leading-jet controls passed through order 4.")


if __name__=="__main__":
    check()
