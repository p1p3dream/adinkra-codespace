"""Homogeneous source of compact complement returns on the balanced time fibre."""
from p05_six_gravitino_aux_floor import Counter, dim, label, mult, one, spin, tensor, twoform, v


def main():
    Q = mult(2, spin)
    U = mult(4, one) + mult(4, v) + mult(2, twoform)
    mid = Counter({(3, 2): 1, (2, 3): 1})
    high = Counter({(4, 1): 1, (1, 4): 1})
    A = mult(21, spin) + mult(12, mid) + mult(4, high)
    I = tensor(Q, U)
    assert dim(I) == 256 and not (I-A) and A-I == spin
    # Exterior square of two copies of each fundamental Weyl spinor.
    wedge2 = mult(6, one) + twoform + mult(4, v)
    T = tensor(wedge2, U) + tensor(Q, A-I)
    assert dim(T) == 928
    print(label(T))
    for c in range(3):
        Z = (mult(21-9*c,one)+mult(9+3*c,twoform)+mult(19,v)
             +Counter({(3,3):7-c,(2,4):4,(4,2):4}))
        assert dim(Z) == 278
        print(c, sum(n*Z[k] for k,n in T.items()), 'complex intertwiner parameters')


if __name__ == '__main__':
    main()
