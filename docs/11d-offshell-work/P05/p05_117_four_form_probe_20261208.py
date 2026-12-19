"""Exterior kinematics only, not a test of membership in the 117 copy."""
from itertools import combinations
from math import comb
from collections import Counter

# Ordered Witt basis k, ell, e1,...,e9. Keep only the transverse
# component after contracting a four-form with k, <k,ell>=1.
def read(w):
    if 1 not in w or 0 in w:
        return None
    return tuple(i for i in w if i != 1), (-1)**w.index(1)


if __name__ == '__main__':
    columns = list(combinations(range(11), 4))
    image = Counter(v for w in columns if (v := read(w)) is not None)
    assert image == Counter((u, 1) for u in combinations(range(2, 11), 3))
    assert len(columns) == 330 and len(image) == 84
    assert comb(10, 4) == 210 and comb(10, 3) == 120
    assert read((1, 2, 3, 4)) == ((2, 3, 4), 1)
    print('generic summands: 210 + 120; transverse projection: rank 84/330; named input: +e123')
