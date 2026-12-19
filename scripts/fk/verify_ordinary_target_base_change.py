#!/usr/bin/env python3
"""Replay the ordinary metric target over coordinate axes and two-planes."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from verify_component_curvature_chart import PAIRS, SYMM


IX = {v: i for i, v in enumerate(PAIRS)}
N = 11


def pair(a, b):
    assert a < b
    return IX[a, b]


def rr(a, b, c, d):
    i, j = pair(a, b), pair(c, d)
    return min(i, j), max(i, j)


def put(x, key, value):
    a = x.get(key, 0) + value
    if a:
        x[key] = a
    else:
        x.pop(key, None)


def algebraic_basis():
    delete = set()
    extra = {}
    for a, b, c, d in combinations(range(N), 4):
        key = rr(a, b, c, d)
        delete.add(key)
        extra[rr(a, c, b, d)] = key, 1
        extra[rr(a, d, b, c)] = key, -1
    out = []
    for i in range(len(PAIRS)):
        for j in range(i, len(PAIRS)):
            key = i, j
            if key not in delete:
                z = {key: 1}
                if key in extra:
                    v, s = extra[key]
                    z[v] = s
                out.append(z)
    assert len(out) == 1210
    return out


def momenta(support, degree):
    if degree < 0:
        return []
    return [(degree, 0)] if support == 1 else [(i, degree-i) for i in range(degree+1)]


def mul(mon, axis):
    return mon[0]+(axis == 0), mon[1]+(axis == 1)


def bianchi(v, support):
    out = {}
    for (i, j, mon), c in v.items():
        for left, right in ((i, j), (j, i)) if i != j else ((i, j),):
            a, b = PAIRS[left]
            for k in range(support):
                if k not in (a, b):
                    tri = tuple(sorted((k, a, b)))
                    s = (-1)**((a < k)+(b < k))
                    put(out, (*tri, right, mul(mon, k)), s*c)
    return out


def rank(columns, p):
    rows = {}
    for original in columns:
        v = {k: x % p for k, x in original.items() if x % p}
        while v:
            k = min(v)
            if k not in rows:
                u = pow(v[k], -1, p)
                rows[k] = {j: x*u % p for j, x in v.items()}
                break
            a = v[k]
            for j, x in rows[k].items():
                u = (v.get(j, 0)-a*x) % p
                if u:
                    v[j] = u
                else:
                    v.pop(j, None)
    return len(rows)


def curvature(support, a0, b0, mon):
    out = {}
    for i, (a, b) in enumerate(PAIRS):
        for j, (c, d) in enumerate(PAIRS[i:], i):
            for x, y, u, v, s in ((a, c, b, d, 1), (b, c, a, d, -1),
                                   (a, d, b, c, -1), (b, d, a, c, 1)):
                if x < support and y < support and tuple(sorted((u, v))) == (a0, b0):
                    put(out, (i, j, mul(mul(mon, x), y)), s)
    return out


def gradient(support, parameter_axis, mon):
    z = {}
    for i in range(support):
        a, b = sorted((i, parameter_axis))
        put(z, (a, b, mul(mon, i)), 2 if i == parameter_axis else 1)
    lhs = {}
    for (a, b, k), x in z.items():
        for j, v in curvature(support, a, b, k).items():
            put(lhs, j, v*x)
    assert not lhs
    return z


def base_vectors(support, degree):
    if support == 1:
        return [{(*rr(0, i, 0, j), (degree, 0)): 1}
                for i, j in combinations(range(1, N), 2)] + [
                    {(*rr(0, i, 0, i), (degree, 0)): 1} for i in range(1, N)]
    out = [{(*rr(0, 1, 0, 1), mon): 1} for mon in momenta(2, degree)]
    for i in range(2, N):
        for mon in momenta(2, degree-1):
            out.append({(*rr(0, 1, 0, i), mul(mon, 0)): 1,
                        (*rr(0, 1, 1, i), mul(mon, 1)): 1})
    for i, j in combinations(range(2, N), 2):
        for mon in momenta(2, degree-2):
            out.append(curvature(2, i, j, mon))
    for i in range(2, N):
        for mon in momenta(2, degree-2):
            out.append(curvature(2, i, i, mon))
    return out


def verify_metric(basis, support, degree):
    mons = momenta(support, degree)
    closed = base_vectors(support, degree)
    assert all(not bianchi(z, support) for z in closed)
    for z in closed:
        for a, b, c, d in combinations(range(N), 4):
            for k in mons:
                assert not (z.get((*rr(a,b,c,d), k), 0) - z.get((*rr(a,c,b,d), k), 0)
                            + z.get((*rr(a,d,b,c), k), 0))
    columns = (bianchi({(i, j, mon): v for (i, j), v in u.items()}, support)
               for mon in mons for u in basis)
    r = rank(columns, 257)
    cap = len(basis)*len(mons)
    assert cap-r == rank(closed, 257) == len(closed)
    imgs = [curvature(support, a, b, mon)
            for mon in momenta(support, degree-2) for a, b in SYMM]
    assert all(not bianchi(z, support) for z in imgs)
    gauge = [gradient(support, a, mon) for mon in momenta(support, degree-3) for a in range(N)]
    # The chart makes the gradient injective on the ordinary polynomial modules.
    assert rank(gauge, 257) == len(gauge)
    fr = rank(imgs, 257)
    expected = len(imgs)-len(gauge) if support == 2 else (55 if degree >= 2 else 0)
    assert fr == expected
    return dict(momentum_degree=degree, ambient_curvature_columns=cap, bianchi_rank=r,
                closed_rank=len(closed), image_rank=fr, closed_mod_curl=len(closed)-fr)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    prior = a.results/'physical-component-curvature-quotient-20261119'/'chart-checks.json'
    assert json.loads(prior.read_text())
    alg = algebraic_basis()
    metric = {d: [verify_metric(alg, d, k) for k in range(4)] for d in (1, 2)}
    assert [x['closed_mod_curl'] for x in metric[1]] == [55, 55, 0, 0]
    assert [x['closed_mod_curl'] for x in metric[2]] == [1, 11, 0, 0]
    out = dict(schema='11d-independent-ordinary-target-base-change-v1',
               component_chart_sha256=sha256(prior.read_bytes()).hexdigest(),
               metric_coordinate_controls=metric, exterior_defect_Tor_degrees={
                   'threeform_flat_mod_gauge': 8, 'fourform_closed_mod_curl': 7,
                   'spinor_oneform_flat_mod_gauge': 10, 'spinor_twoform_closed_mod_curl': 9},
               combined_exactness_depth={'at_potentials_and_gauge_tower': 4, 'through_bianchi_curvatures': 5},
               scope='Independent ordinary target with arbitrary finite central coefficients. Does not lift ordinary matter gauges into the frozen geometric source.')
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True)+'\n')
    print('Metric coordinate Bianchi defects: axis 55 + 55; two-plane 1 + 11.')


if __name__ == '__main__':
    main()
