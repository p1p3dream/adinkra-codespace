"""Exact B5 dimension cutoff for the vertex-fibre obstruction."""
from fractions import Fraction
from itertools import product
import json


def dim(a):
    n = len(a)
    rho = tuple(2 * (n-i) - 1 for i in range(n))
    x = [r + 2 * sum(a[i:-1]) + a[-1] for i, r in enumerate(rho)]
    d = Fraction(1)
    for i in range(n):
        d *= Fraction(x[i], rho[i])
        for j in range(i):
            d *= Fraction(x[j]**2-x[i]**2, rho[j]**2-rho[i]**2)
    assert d.denominator == 1
    return int(d)


def cut(parity, cutoff):
    # Outside this box a single coordinate already reaches the cutoff.
    caps = []
    for i in range(5):
        v = [0]*5
        while dim(v) < cutoff:
            v[i] += 1
        caps.append(v[i])
    return {''.join(map(str, a)): dim(a) for a in product(*(range(c) for c in caps))
            if a[-1] % 2 == parity and dim(a) < cutoff}


if __name__ == '__main__':
    even, odd = cut(0, 230), cut(1, 320)
    assert even == {'00000': 1, '10000': 11, '01000': 55, '20000': 65, '00100': 165}
    assert odd == {'00001': 32}
    assert dim([1, 0, 0, 0, 1]) == 320
    print(json.dumps({'even_below_230': even, 'odd_below_320': odd,
                      'vertex_fibre_lower_bound': 230 + 320}, sort_keys=True))
