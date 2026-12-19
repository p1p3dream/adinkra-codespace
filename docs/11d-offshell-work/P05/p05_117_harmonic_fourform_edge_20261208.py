"""Maximal harmonic edge, in the enclosing coefficient module (not the cyclic copy)."""
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import comb

# Doubled B4 spinor weights in the extremal B5 spinor slice.
sw = list(product((-1, 1), repeat=4))
sym4 = Counter(tuple(map(sum, zip(*term))) for term in combinations_with_replacement(sw, 4))
assert sum(sym4.values()) == comb(19, 4) == 3876

def multiplicity(lam):
    """Weight coefficient after multiplying by the B4 Weyl denominator."""
    rho = (7, 5, 3, 1)
    m = 0
    for p in permutations(range(4)):
        inv = sum(p[i] > p[j] for j in range(4) for i in range(j))
        for s in sw:
            key = tuple(lam[i]+rho[i]-s[i]*rho[p[i]] for i in range(4))
            m += (-1)**(inv+s.count(-1)) * sym4[key]
    return m

if __name__ == "__main__":
    table = {l: multiplicity(l) for l in ((0,0,0,0),(2,0,0,0),(4,0,0,0),(2,2,2,0))}
    assert list(table.values()) == [1, 1, 1, 0]
    print("Sym4(16):", table, "; four-form harmonic degree 11 absent")
