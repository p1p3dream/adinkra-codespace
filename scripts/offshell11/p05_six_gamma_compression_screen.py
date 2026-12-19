"""Per-copy transversality screen for a balanced external-spin quotient at e0."""
from itertools import combinations
from p05_doublet_gauge_spin32 import Data, Lift, I, eye, join, rank, s, zero


def main():
    d = Data()
    J = d.g[5] * d.g[6]
    for phase in (I, -I):
        eig = join(((J - phase * eye(32)) * d.E).nullspace())
        basis = d.E * eig
        assert basis.cols == 4
        spin = Lift(basis)
        g = [spin.coordinates(a * basis) for a in d.g[:5]]
        sig = [int((a*a)[0,0]) for a in g]
        assert all(a*a == e*eye(4) for e,a in zip(sig,g))
        # The time projection of each gamma-trace vector is injective.
        assert rank(g[0]) == 4
        tr = s.SparseMatrix.hstack(*(e*a for e,a in zip(sig,g)))
        v = join(tr.nullspace())
        assert v.cols == 16 and zero(tr*v)
        blocks = [g[a]*v[4*b:4*b+4,:] - g[b]*v[4*a:4*a+4,:]
                  for a,b in combinations(range(5),2)]
        # The (0,a) components alone recover a gamma-traceless vector-spinor.
        assert rank(s.SparseMatrix.vstack(*blocks[:4])) == 16
    print('both spin copies: temporal projection ranks 4 and 16; 7*4+4*16 = 92')


if __name__ == '__main__':
    main()
