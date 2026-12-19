#!/usr/bin/env python3
"""Exact finite coefficient checks for the timelike flat-A3 injectivity proof.

The Casimir bound used to conclude injectivity on the full Clifford module is
proved in docs/physical-fk-frozen-ordinary-kernel-factorization-20261119.md.
"""
import argparse
import hashlib
from itertools import combinations, product
import json
from pathlib import Path

PIN = "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4"
S = 32
SPATIAL = tuple(range(1, 11))
PAIRS = tuple(combinations(SPATIAL, 2))
ID = tuple((s, 1) for s in range(S))


def accum(target, key, value):
    v = target.get(key, 0) + value
    if v:
        target[key] = v
    elif key in target:
        del target[key]


def axpy(target, src, c=1):
    for key, value in src.items():
        accum(target, key, c * value)
    return target


def signed_comp(a, b):
    return tuple((a[t][0], c * a[t][1]) for t, c in b)


def signed_transpose(a):
    out = [None] * S
    for s, (t, c) in enumerate(a):
        out[t] = (s, c)
    return tuple(out)


def spin_on_values(values, p):
    ans = {}
    for (word, spin), c in values.items():
        t, u = p[spin]
        accum(ans, (word, t), u * c)
    return ans


def scale_perm(p, c):
    return tuple((t, c * u) for t, u in p)


def exterior_gamma(gamma, values, wedge=False, axes=range(11)):
    ans = {}
    for (mask, spin), c in values.items():
        for axis in axes:
            bit = 1 << axis
            if bool(mask & bit) == wedge:
                continue
            t, u = gamma[axis][spin]
            sign = (-1) ** ((mask & (bit - 1)).bit_count())
            if wedge and axis == 0:
                sign = -sign
            accum(ans, (mask ^ bit, t), c * u * sign)
    return ans


def p_times_ten(g, v):
    spatial = {k: x for k, x in v.items() if k[0] != 1}
    ans = {k: 10 * x for k, x in spatial.items()}
    trace = exterior_gamma(g, spatial, axes=SPATIAL)
    return axpy(ans, exterior_gamma(g, trace, wedge=True, axes=SPATIAL), -1)


def q_quad(m):
    """q^T M q in ordered q words with {q_a,q_b}=2 delta_ab."""
    ans = {}
    for b, (a, c) in enumerate(m):
        if a == b:
            accum(ans, 0, c)
        elif a < b:
            accum(ans, (1 << a) | (1 << b), c)
        else:
            accum(ans, (1 << a) | (1 << b), -c)
    return ans


def pair_generator(j, k, pair):
    """L_jk e_k=e_j, L_jk e_j=-e_k, induced on spatial two-forms."""
    outputs = {}
    for n, axis in enumerate(pair):
        if axis not in (j, k):
            continue
        m = list(pair)
        m[n] = j if axis == k else k
        if m[0] == m[1]:
            continue
        coeff = (1 if axis == k else -1) * (1 if m[0] < m[1] else -1)
        accum(outputs, tuple(sorted(m)), coeff)
    return outputs


def metric_and_spin_checks(g, b):
    assert all(b[a][s][0] == int(a == s) for a in range(S) for s in range(S))
    assert signed_comp(g[0], g[0]) == scale_perm(ID, -1)
    for j in SPATIAL:
        assert signed_transpose(g[j]) == g[j]
        assert signed_comp(g[j], g[j]) == ID
        for k in range(j):
            assert signed_comp(g[j], g[k]) == scale_perm(signed_comp(g[k], g[j]), -1)


def projection_checks(g):
    def T(v):
        return exterior_gamma(g, v)

    def W(v):
        return exterior_gamma(g, v, wedge=True)

    for j, k in PAIRS:
        for s in range(S):
            b = {((1 << j) | (1 << k), s): 1}
            y = exterior_gamma(g, b, axes=SPATIAL)
            one_form = T(T({(mask | 1, t): x for (mask, t), x in b.items()}))
            lhs = p_times_ten(g, one_form)
            rhs = spin_on_values(p_times_ten(g, y), g[0])
            assert not axpy(lhs, rhs, 2), (j, k, s)
    for j in range(11):
        for s in range(S):
            v = {(1 << j, s): 1}
            z = T(T(W(W(v))))
            want = axpy(axpy({}, v, 144), W(T(v)), 36)
            assert z == want
            assert not axpy(p_times_ten(g, z), p_times_ten(g, v), -144)


def gram_checks(g):
    gammapairs = {ab: signed_comp(g[ab[0]], g[ab[1]]) for ab in PAIRS}
    quadratics = {(j, k): q_quad(signed_comp(g[j], g[k]))
                  for j in SPATIAL for k in SPATIAL}
    pair_entries = {p: ((p[0], p[1], 1), (p[1], p[0], -1)) for p in PAIRS}
    for b, c in product(PAIRS, repeat=2):
        gram10 = {}
        for j, i, sign in pair_entries[b]:
            for k, f, sign2 in pair_entries[c]:
                if i == f:
                    axpy(gram10, quadratics[j, k], 10 * sign * sign2)
        wtwt = signed_comp(signed_transpose(gammapairs[b]), gammapairs[c])
        axpy(gram10, q_quad(wtwt), -4)
        desired = {0: 512} if b == c else {}
        for j, k in PAIRS:
            z = pair_generator(j, k, c).get(b, 0)
            if z:
                axpy(desired, quadratics[j, k], 6 * z)
        assert gram10 == desired, (b, c, gram10, desired)


def cartan_checks(g):
    groups = [signed_comp(g[1 + 2 * j], g[2 + 2 * j]) for j in range(5)]
    traces = []
    for mask in range(32):
        v = ID
        for j, G in enumerate(groups):
            if (mask >> j) & 1:
                v = signed_comp(v, G)
        traces.append(sum(z for i, (j, z) in enumerate(v) if i == j))
    assert traces == [32] + [0] * 31
    for a, b in combinations(groups, 2):
        assert signed_comp(a, b) == signed_comp(b, a)
    assert all(signed_comp(a, a) == scale_perm(ID, -1) for a in groups)
    maxima = [sum(max(0, (s[0] + s[1]) // 2)
                   for s in product((-1, 1), repeat=5)
                   if s[0]*s[1]*s[2]*s[3]*s[4] == parity)
              for parity in (1, -1)]
    assert maxima == [4, 4]
    return maxima


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    payload = args.fixture.read_bytes()
    assert hashlib.sha256(payload).hexdigest() == PIN
    data = json.loads(payload)
    g = [tuple(map(tuple, a)) for a in data["gamma_columns"]]
    metric_and_spin_checks(g, data["translation_i_coefficients"])
    projection_checks(g)
    gram_checks(g)
    maxima = cartan_checks(g)
    out = {
        "schema": "11d-frozen-timelike-flat-A3-gram-v1",
        "timelike_translation_and_gamma_sha256": PIN,
        "projection_columns_T2_e0_wedge": len(PAIRS) * S,
        "projection_and_T2W2_columns": 11 * S,
        "gram_pairs_compared_coefficientwise": len(PAIRS)**2,
        "gram_times_ten": {"identity": 512, "L_dot_J": 48},
        "half_spin_fock_highest_weight_theta_bound_both_chiralities": maxima,
        "gram_positive_lower_bound": (512 - 48 * max(maxima)) // 10,
        "faithful_Clifford_module_dimension": 2**16,
        "flat_A3_spatial_input_dimension_per_simple_module": len(PAIRS) * 2**16,
        "kernel_on_timelike_fibre": 0,
    }
    args.output.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
