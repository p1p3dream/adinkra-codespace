#!/usr/bin/env python3
"""Replay one exact six-row Cartan boundary certificate from archived gauge values."""
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from itertools import combinations_with_replacement

import probe_quartic_pure_spinor_raw_n8_joined_closure as cl

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / 'docs/scalar-superfield-pure-spinor-raw-n8-actual-image-20261201.json'
ARCHIVE_SHA = '8a745a0eb8a2b88c2c40d1506a8e33c340af39cee598a356ab1ba765979993ad'
POINT = ((0, 1), (24, 1))
OLD_POINT = ((0, 1), (7, 1), (24, 1), (31, 1))
ETA = (-1, -1, -1, -1)
ROWS = (
    (0, 172, (0, 1, 2, 3, 4, 8, 9, 10, 11, 12, 13, 14, 15)),
    (0, 232, (0, 1, 2, 4, 7, 8, 9, 10, 11, 12, 13, 14, 15)),
    (1, 168, (0, 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14, 15)),
    (1, 188, (0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14)),
    (1, 234, (0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 12, 13, 15)),
    (2, 232, (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14)),
)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def diff(vec, point):
    out = defaultdict(F)
    for (r, u, m), c in vec.items():
        for j, scale in point:
            if j >= 16:
                for v, s in cl.pc.g(j-16, u).items():
                    out[r, v, m] += scale*c*s
            elif j not in m:
                q = (j,)+m
                out[r+1, u, tuple(sorted(q))] += scale*c*cl.pc.sign(q)*(-1)**u.bit_count()
    return {k: v for k, v in out.items() if v}


def root_chart(tbl):
    """Pick the literal long-root matrix and normalize its 0->24 coefficient."""
    g = cl.gram
    delta = tuple(a-b for a, b in zip(g.W[24], g.W[0]))
    assert delta == (-2, -2, 0, 0, 0)
    for word in sorted(tbl[7, 0, 2]):
        n = {(31-i, j): c[word]*g.C[i] for (i, j, r), c in tbl.items()
             if r == 2 and word in c}
        if (24, 0) not in n:
            continue
        assert all(tuple(a-b for a, b in zip(g.W[i], g.W[j])) == delta for i, j in n)
        assert not ({i for i, j in n} & {j for i, j in n})
        assert {i for i, j in n if j == 0} == {24}
        return word, n[24, 0], len(n)
    raise AssertionError('missing long root')


def determinant(square):
    work = [list(row) for row in square]
    result = F(1)
    for k in range(len(work)):
        pivot = next((i for i in range(k, len(work)) if work[i][k]), None)
        if pivot is None:
            return F(0)
        if pivot != k:
            result = -result
            work[k], work[pivot] = work[pivot], work[k]
        result *= work[k][k]
        for i in range(k+1, len(work)):
            t = work[i][k]/work[k][k]
            for j in range(k, len(work)):
                work[i][j] -= t*work[k][j]
    return result


def main():
    data = ARCHIVE.read_bytes()
    assert sha256(data).hexdigest() == ARCHIVE_SHA
    doc = json.loads(data)
    assert tuple(map(tuple, doc['pure_point'])) == OLD_POINT
    assert tuple(doc['polynomial_degree_two_dimensions']) == (6, 8, 2)
    src = [{(r, u, tuple(m)): F(c) for r, u, m, c in col}
           for col in doc['gauge_evaluation_basis']]
    assert len(src) == 16
    old = [diff(x, OLD_POINT) for x in src]
    assert all(not diff(x, OLD_POINT) for x in old)
    assert all([str(x.get((r, u, tuple(m)), 0)) for x in old] == row[:-1]
               for (r, u, m), row in zip(doc['probes'], doc['exact_image_and_field_rows']))
    tbl = cl.gram.load_gamma()
    word, norm, nnz = root_chart(tbl)
    assert cl.gram.pure(POINT, tbl)
    sums = defaultdict(int)
    for i, c in POINT:
        for j, d in POINT:
            for w, z in tbl.get((i, j, 2), {}).items():
                sums[w] += c*d*z
    assert not any(sums.values())
    _, dualw, *_ = cl.pc.active_data()
    torus = {i: dot(ETA, cl.gram.W[i][1:]) for i, _ in OLD_POINT}
    minima = {s: min(torus[i] for i, _ in OLD_POINT if (i < 16) == s) for s in (False, True)}
    assert POINT == tuple((i, x) for i, x in OLD_POINT if torus[i] == minima[i < 16])
    support_weights = [{cl.sum_weight(a+b)
                        for a in combinations_with_replacement((24, 31), 2-r)
                        for b in combinations_with_replacement((0, 7), r)} for r in range(3)]
    restricted = []
    for x in src:
        out = {}
        for (r, u, m), value in x.items():
            w = tuple(a-b for a, b in zip(cl.sum_weight(m), dualw[u]))
            assert w in support_weights[r]
            exponent = dot(ETA, w) - ((2-r)*minima[False]+r*minima[True])
            assert exponent >= 0
            if exponent == 0:
                out[r, u, m] = value
        restricted.append(out)
    images = [diff(x, POINT) for x in restricted]
    assert all(not diff(x, POINT) for x in images)
    rows = [[x.get(key, F(0)) for x in images] for key in ROWS]
    pivots = (2, 3, 4, 5, 8, 12)
    minor = [[a[i] for i in pivots] for a in rows]
    det = determinant(minor)
    assert det == 589824
    print(json.dumps({
        'schema': 'p05-full32-cartan-boundary-minor-v1',
        'archive_sha256': ARCHIVE_SHA, 'archive_boundary_rows_checked': len(doc['probes']),
        'old_point': OLD_POINT, 'cartan_point': POINT, 'integer_torus_doubled_weight': ETA,
        'negative_root_gamma_word': word, 'unnormalized_0_to_24_coefficient': norm,
        'nilpotent_root_nonzeros': nnz, 'torus_weights': torus,
        'restricted_gauge_nonzeros': list(map(len, restricted)),
        'd_squared_zero_columns': len(images), 'rank_by_row_bidegree': [2, 3, 1],
        'selected_rows': ROWS, 'zero_based_columns': pivots,
        'selected_minor': [list(map(str, row)) for row in minor], 'determinant': str(det),
        'scope': 'Characteristic-zero surjectivity on the six-dimensional compact invariant Cartan ghost-three cochain sector at radical count three and fixed nonzero null momentum.'
    }, indent=2))


if __name__ == '__main__':
    main()
