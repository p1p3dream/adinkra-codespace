#!/usr/bin/env python3
"""Exact small Weyl-character sizes for the metric closure top map."""
import itertools as it
import json
import math
from collections import Counter

import numpy as np

DIM = 5
SIGNS = tuple(it.product((-1, 1), repeat=DIM))
SHAPES = {
    "scalar": (0, 0, 0, 0, 0),
    "vector": (1, 0, 0, 0, 0),
    "two_form": (1, 1, 0, 0, 0),
    "symmetric_traceless": (2, 0, 0, 0, 0),
    "weyl": (2, 2, 0, 0, 0),
}


def spin(n):
    return tuple(it.product((-1, 1), repeat=n))


def symmetric(weights, degree):
    return Counter(tuple(map(sum, zip(*word))) for word in it.combinations_with_replacement(weights, degree))


def shift_add(dst, src, shift, coefficient=1):
    # Each axis is indexed by half the offset from its most negative weight.
    sl = tuple(slice(k, k + src.shape[0]) for k in shift)
    dst[sl] += coefficient * src


def exterior(weights, degree):
    n = len(weights[0])
    e = [np.zeros((j + 1,) * n, dtype=np.int64) for j in range(degree + 1)]
    e[0].fill(1)
    for i, w in enumerate(weights):
        for j in range(min(i + 1, degree), 0, -1):
            shift_add(e[j], e[j - 1], tuple((x + 1) // 2 for x in w))
    assert int(e[-1].sum()) == math.comb(len(weights), degree)
    return e[-1]


def mul(e, weights, degree):
    n = e.ndim
    dst = np.zeros((e.shape[0] + degree,) * n, dtype=np.int64)
    for w, c in weights.items():
        shift_add(dst, e, tuple((x + degree) // 2 for x in w), c)
    assert int(dst.sum()) == int(e.sum()) * sum(weights.values())
    return dst


def tensor(a, b):
    result = Counter()
    for x, m in a.items():
        for y, n in b.items():
            result[tuple(i + j for i, j in zip(x, y))] += m * n
    return result


def subtract(a, b):
    out = Counter(a)
    out.subtract(b)
    assert all(v >= 0 for v in out.values())
    return +out


def coefficient(arr, w):
    z = tuple(x + arr.shape[0] - 1 for x in w)
    assert all(x % 2 == 0 for x in z)
    j = tuple(x // 2 for x in z)
    if any(not 0 <= a < arr.shape[0] for a in j):
        return 0
    return int(arr[j])


def mult(arr, high):
    # [e^(high+rho)] (character times alternating sum e^(w rho)).
    n = arr.ndim
    rho = tuple(range(2 * n - 1, 0, -2))
    v = 0
    for p in it.permutations(range(n)):
        psgn = (-1) ** sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))
        for sg in it.product((-1, 1), repeat=n):
            w = tuple(2 * h + r - s * rho[j] for h, r, s, j in zip(high, rho, sg, p))
            v += psgn * math.prod(sg) * coefficient(arr, w)
    assert v >= 0
    return v


def exterior2_character(weights):
    return Counter(tuple(x+y for x, y in zip(a, b)) for a, b in it.combinations(weights, 2))


def boundary_width(internal, shapes, r3, s):
    # Domain is lambda3/theta(internal-3). At internal degrees 9 and 11
    # the Tor table has no cohomology at or to the left of this domain.
    # Thus alternating character dimensions of the four-term tail
    # give the rank of q0 on every isotype separately.
    ss = symmetric(SIGNS, 2)
    zero5 = (0,) * 5
    v = Counter({zero5: 1})
    for j in range(5):
        for sign in (-2, 2):
            v[tuple(sign if i == j else 0 for i in range(5))] = 1
    ret = dict.fromkeys(shapes, 0)
    levels = (Counter({zero5: 1}), s, subtract(ss, v), r3)
    for j, rj in enumerate(levels):
        panel = mul(exterior(SIGNS, internal-j), tensor(rj, s), j+1)
        for typ in shapes:
            ret[typ] += (-1) ** (3-j) * mult(panel, SHAPES[typ])
    return ret


def main():
    zero5 = (0,) * 5
    s = Counter(SIGNS)
    v = Counter({zero5: 1})
    for j in range(5):
        for sign in (-2, 2):
            v[tuple(sign if i == j else 0 for i in range(5))] = 1
    # F1 has the eleven quadrics; the first syzygies are internal degree 4.
    r3 = subtract(symmetric(SIGNS, 3), tensor(v, s))
    assert sum(r3.values()) == 5632
    r3s = tensor(r3, s)
    # A6, B8 primitives in the Lorentz-stable ambient bidegrees.
    a6 = mul(exterior(SIGNS, 6), r3s, 4)
    b8 = mul(exterior(SIGNS, 8), r3s, 4)
    low_types = ("scalar", "two_form", "symmetric_traceless", "weyl")
    b8_mult = {key: mult(b8, SHAPES[key]) for key in low_types}

    s9 = spin(4)
    zero4 = (0,) * 4
    r4a = subtract(symmetric(s9, 4), symmetric(s9, 2))
    r5a = subtract(symmetric(s9, 5), symmetric(s9, 3))
    assert sum(r4a.values()) == 3740
    # Six radical theta factors, radical spectator, and respectively one
    # or zero active theta factors. The active-only ideal is one quadric.
    r3a = subtract(symmetric(s9, 3), Counter(s9))
    prim_a = mul(exterior(s9, 6), tensor(r3a, Counter(s9)), 4)
    prim_b = mul(exterior(s9, 6), tensor(r3a, tensor(Counter(s9), exterior2_character(s9))), 6)
    top = mul(exterior(s9, 6), tensor(r4a, tensor(Counter(s9), Counter(s9))), 6)
    target = mul(exterior(s9, 6), tensor(r5a, Counter(s9)), 6)
    top_singlets = mult(top, zero4)
    target_singlets = mult(target, zero4)
    a6_image = boundary_width(9, ("vector",), r3, s)
    b8_image = boundary_width(11, low_types, r3, s)
    print(json.dumps({
        "schema": "p05-full32-nonminimal-metric-filtration-characters-v1",
        "A6_vector_multiplicity": mult(a6, SHAPES["vector"]),
        "B8_allowed_multiplicities": b8_mult,
        "B8_total_compact_weight_zero_width": sum(b8_mult.values()),
        "q0_A6_vector_image_width": a6_image["vector"],
        "q0_B8_allowed_image_widths": b8_image,
        "q0_B8_total_compact_image_width": sum(b8_image.values()),
        "unrestricted_active_A6_top_singlets": mult(prim_a, zero4),
        "unrestricted_active_B8_top_singlets": mult(prim_b, zero4),
        "literal_top_compact_singlets": top_singlets,
        "active_q0_top_target_compact_singlets": target_singlets,
        "active_q0_closed_compact_top_size": top_singlets - target_singlets,
        "scope": "Ambient character widths and fixed-bidegree Koszul ranks before top projection. The closed top size uses surjectivity of the active Koszul map onto positive lambda degree. No rank of the pinned top map on the joint primitive images.",
    }, indent=2))


if __name__ == "__main__":
    main()
