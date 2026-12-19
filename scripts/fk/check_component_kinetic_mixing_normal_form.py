#!/usr/bin/env python3
"""Small exact control for parity signs and polynomial gauge-preserving kinetic shears."""
from sympy import Matrix, diag, expand, eye, symbols, zeros

p, q = symbols("p q", real=True)
ORIGIN = {p: 0, q: 0}


def adjoint(a):
    return a.subs({p: -p, q: -q}, simultaneous=True).T


def clean(a):
    return a.applyfunc(expand)


def block(a, b, c, d):
    return a.row_join(b).col_join(c.row_join(d))


def check():
    g = Matrix([p, q, 0])
    c = Matrix([[-q, p, 0], [0, 0, p]])
    for epsilon, h in [(1, diag(2, -1)), (-1, Matrix([[0, 1], [-1, 0]]))]:
        shift = h.inv() * c
        effective = c.T * c if epsilon == 1 else p * c.T * c
        cross = epsilon * adjoint(c)
        kinetic = block(effective + cross * shift, cross, c, h)
        t = block(eye(3), zeros(3, 2), shift, eye(2))
        ti = block(eye(3), zeros(3, 2), -shift, eye(2))
        assert clean(t * ti) == eye(5)
        assert clean(kinetic - epsilon * adjoint(kinetic)) == zeros(5)
        assert clean(adjoint(ti) * kinetic * ti - diag(effective, h)) == zeros(5)
        gauge = g.col_join(zeros(2, 1))
        assert clean(kinetic * gauge) == zeros(5, 1)
        assert clean(t * gauge) == gauge
        if epsilon == -1:
            # Deliberately apply the even-sector Schur formula in the odd sector.
            bad = kinetic[:3, :3] - adjoint(c) * shift
            assert clean(bad - effective) != zeros(3)

        o = Matrix([[1, 0, p], [0, q, 0], [p, 1, 2]])
        l = Matrix([[1, p], [1, 2], [q, 0]])
        m = Matrix([[2, 1, p], [1, 0, -1]])
        n = Matrix([[0, q], [1, 2]])
        actual = t * block(o, l, m, n) * ti
        expected = block(o - l * shift, l, m + shift * o - n * shift - shift * l * shift,
                         n + shift * l)
        assert clean(actual - expected) == zeros(5)
        tests = [
            (actual[:3, :3], o, -l * shift),
            (actual[:3, 3:], l, zeros(3, 2)),
            (actual[3:, :3], m, shift * o - n * shift),
            (actual[3:, 3:], n, shift * l),
        ]
        for new, old, delta in tests:
            assert clean(new - old).subs(ORIGIN) == zeros(*old.shape)
            assert all(clean((new - old - delta).diff(r)).subs(ORIGIN) == zeros(*old.shape)
                       for r in (p, q))
    print("Both parity shears, gauge preservation and first jets pass; wrong odd Schur sign detected.")


if __name__ == "__main__":
    check()
