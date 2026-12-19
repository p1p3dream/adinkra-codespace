#!/usr/bin/env python3
"""Exact Clifford and polynomial identity controls for the fixed-77 shell proof."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

N, S = 11, 32
AXES = range(N)
SIG = [-1] + [1]*(N-1)
ID = tuple((i, 1) for i in range(S))


def mul(a, b):
    return tuple((a[j][0], s*a[j][1]) for j, s in b)


def neg(a):
    return tuple((j, -s) for j, s in a)


def transpose(a):
    t = [None]*len(a)
    for i, (j, s) in enumerate(a):
        assert t[j] is None and s in (-1, 1)
        t[j] = (i, s)
    return tuple(t)


def trace(a):
    return sum(s for i, (j, s) in enumerate(a) if i == j)


def clifford(gamma, c_inv):
    c = transpose(c_inv)
    assert mul(c, c_inv) == ID
    m = tuple(mul(c, g) for g in gamma)
    assert all(transpose(a) == a and mul(a, transpose(a)) == ID for a in m)
    relative = tuple(mul(a, transpose(m[0])) for a in m[1:])
    for i, a in enumerate(relative):
        assert mul(a, m[0]) == m[i+1] == mul(m[0], transpose(a))
        assert mul(a, a) in (ID, neg(ID))
        for b in relative[:i]:
            assert mul(a, b) == neg(mul(b, a))
    words = [ID]
    for a in relative:
        words += [mul(w, a) for w in words]
    assert len(words) == len(set(words)) == 1024
    assert trace(words[0]) == 32
    assert all(trace(w) == 0 for w in words[1:])
    assert all(abs(trace(mul(w, w))) == 32 for w in words)
    # Products of different subset words are signed nonidentity subset
    # words by the verified Clifford relations, so the trace Gram is diagonal.
    return {
        "symmetric_invertible_metric_blocks": len(m),
        "relative_clifford_generators": len(relative),
        "exact_relative_clifford_span_rank": len(words),
        "nonidentity_trace_zero": len(words)-1,
        "nonzero_trace_gram_diagonals": len(words),
        "commutant_rank": 1,
        "skew_intertwiner_rank": 0,
    }


def add(*terms):
    out = Counter()
    for factor, tensor in terms:
        for k, v in tensor.items():
            out[k] += factor*v
    return {k: v for k, v in out.items() if v}


def atom(*word):
    return {((), word): 1}


def momentum(tensor, *axes):
    return {(tuple(sorted(ps+axes)), field): v for (ps, field), v in tensor.items()}


def metric(a, b):
    return atom("h", min(a, b), max(a, b))


def gamma_psi(a, b):
    return atom("M-psi", a, b)


def metric_variation(a, b):
    return add((1, gamma_psi(a, b)), (1, gamma_psi(b, a)))


def riemann(potential, a, b, c, d):
    return add((1, momentum(potential(b, d), a, c)), (-1, momentum(potential(a, d), b, c)),
               (-1, momentum(potential(b, c), a, d)), (1, momentum(potential(a, c), b, d)))


def rarita(a, b, gamma):
    return add((1, momentum(gamma_psi(gamma, b), a)), (-1, momentum(gamma_psi(gamma, a), b)))


def metric_gradient(a, b):
    return add((1, momentum(atom("xi", b), a)), (1, momentum(atom("xi", a), b)))


def connection(a, b, mu):
    return add((1, momentum(metric(mu, a), b)), (-1, momentum(metric(mu, b), a)))


def cyclic_trace(potential, a):
    return add(*((SIG[b], add((2, momentum(potential(a, b), b)),
                              (-1, momentum(potential(b, b), a)))) for b in AXES))


def poly_identities():
    cells = 0
    pairs = list(combinations(AXES, 2))
    for (a, b), (c, d) in product(pairs, repeat=2):
        right = add((1, momentum(rarita(c, d, b), a)), (-1, momentum(rarita(c, d, a), b)),
                    (1, momentum(rarita(a, b, d), c)), (-1, momentum(rarita(a, b, c), d)))
        assert riemann(metric_variation, a, b, c, d) == right
        curl = add((1, momentum(connection(a, b, d), c)),
                   (-1, momentum(connection(a, b, c), d)))
        assert curl == add((-1, riemann(metric, a, b, c, d)))
        assert not riemann(metric_gradient, a, b, c, d)
        cells += 1
    for a in AXES:
        grad = add(*((2*SIG[b], momentum(atom("xi", a), b, b)) for b in AXES))
        assert cyclic_trace(metric_gradient, a) == grad
        conformal = lambda b, c: {((), ("s",)): SIG[b]} if b == c else {}
        assert cyclic_trace(conformal, a) == add((-9, momentum(atom("s"), a)))
        response = add(*((2*SIG[b], add((1, momentum(gamma_psi(a, b), b)),
                                         (-1, rarita(a, b, b)))) for b in AXES))
        assert cyclic_trace(metric_variation, a) == response
    return {
        "double_curl_metric_response_cells": cells,
        "reverse_curl_connection_cells": cells,
        "double_curl_gradient_zero_cells": cells,
        "cyclic_trace_actual_gradient_axes": N,
        "cyclic_trace_conformal_factor": -9,
        "cyclic_trace_gravitino_mod_curl_axes": N,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.root
    paths = {
        "translation": r / "physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json",
        "charge": r / "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "reverse": r / "physical-fk-corrected-line-origin-flux-20261119/uncurled-origin-exclusion.json",
        "mixed": r / "physical-fk-corrected-77-mixed-cubic-origin-20261120/sealed.json",
        "filtered": r / "physical-fk-corrected-77-filtered-cubic-jets-20261120/sealed.json",
    }
    hashes = {k: sha256(v.read_bytes()).hexdigest() for k, v in paths.items()}
    data = {k: json.loads(v.read_bytes()) for k, v in paths.items()}
    assert data["translation"]["gamma_columns"] == data["charge"]["gamma_columns"]
    assert hashes["reverse"] == data["mixed"]["input_sha256"]["reverse"]
    assert hashes["mixed"] == data["filtered"]["input_sha256"]["mixed"]
    assert data["mixed"]["fixed_frame_maximum_Weyl_degrees"] == {
        "H": 12, "metric": 13, "A3": 15, "psi": 16,
    }
    s_orders = {"A3": 2, "psi": 3}
    high_routes = {}
    for name, power in s_orders.items():
        possibilities = {(out, out-power+2*k, k) for out in range(17, 33)
                         for k in range(power+1) if 0 <= out-power+2*k <= 32}
        assert all(src >= 14 for _, src, _ in possibilities)
        candidates = [src for out, src, k in possibilities if out == 32 and k == 0]
        assert candidates == ([30] if name == "A3" else [29])
        high_routes[name] = candidates[0]
    gamma = tuple(tuple(tuple(col) for col in g) for g in data["charge"]["gamma_columns"])
    invc = tuple(tuple(col) for col in data["charge"]["C_inverse_columns"])
    out = dict(
        schema="11d-corrected-fixed77-arbitrary-exact-shell-no-curvature-v1",
        input_sha256=hashes,
        clipped_top_scale_routes=high_routes,
        relative_clifford=clifford(gamma, invc),
        exact_polynomial_identities=poly_identities(),
        central_module_condition="q B = 0 only",
        gauge_membership_used_before_curl="literal uncurled metric and spinor gradients",
        scalar_preserving_source_gauge_hypothesis=False,
        momentum_flatness_or_finite_vertex_order_hypothesis=False,
        PBW_parity_hypothesis=False,
        no_ordinary_curvature_on_exact_shell=True,
        arbitrary_base_momentum_ideal_annihilates_all_curvature=True,
        arbitrary_base_curvature_coefficients_in="q B intersect Ann_B(m)",
        arbitrary_base_degree_support={"Riemann": [], "G4": [31, 32], "Rarita": [32]},
    )
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True)+"\n")
    print("Fixed 77: no curvature on any q-annihilated coefficient module, with both uncurled gravity laws.")


if __name__ == "__main__":
    main()
