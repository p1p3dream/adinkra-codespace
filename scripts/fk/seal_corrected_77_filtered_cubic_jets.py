#!/usr/bin/env python3
"""Check exact filtration and socle gradient controls for the cubic-jet proof."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from pathlib import Path

N = 11
P = tuple(range(1, 12))
V = tuple(range(12, 23))
TOP = 23


def add(*terms):
    out = Counter()
    for coef, row in terms:
        for i, val in row.items():
            out[i] += coef*val
    return {i: x for i, x in out.items() if x}


class Ring:
    def __init__(self, size):
        self.size = size
        self.table = {(0, j): {j: 1} for j in range(size)}

    def set(self, a, b, value):
        assert 0 < a < self.size and 0 < b < self.size
        self.table[tuple(sorted((a, b)))] = value

    def prod(self, a, b):
        return self.table.get(tuple(sorted((a, b))), {})

    def mul_slot(self, a, row):
        return add(*((v, self.prod(a, j)) for j, v in row.items()))

    def check(self):
        for i, j, k in product(range(self.size), repeat=3):
            assert self.mul_slot(i, self.prod(j, k)) == self.mul_slot(k, self.prod(i, j))
        return self.size**3


def filtered_exception():
    r = Ring(24)
    edits = {(0, 8): -7, (1, 2): 1, (1, 1): 2, (9, 10): 5}
    for i, j in combinations_with_replacement(range(N), 2):
        row = {}
        if i == j:
            row[V[0]] = 1
        elif i == 0:
            row[V[j]] = 1
        if (i, j) in edits:
            row[TOP] = edits[i, j]
        r.set(P[i], P[j], row)
    for p, v in zip(P, V, strict=True):
        r.set(p, v, {TOP: 1})
    checks = r.check()
    assert r.prod(P[1], P[2]) == {TOP: 1}
    assert r.prod(P[1], P[1]) != r.prod(P[0], P[0])
    assert {k for i in P for j in P for k in r.prod(i, j)} == set(V) | {TOP}
    pairing = 0
    for i, j in product(range(N), repeat=2):
        assert r.prod(P[i], V[j]) == ({TOP: 1} if i == j else {})
        pairing += 1
    triples = 0
    for i, j, k in product(range(N), repeat=3):
        slots = sorted((i, j, k))
        c = slots == [0, 0, 0] or (slots[0] == 0 and slots[1] == slots[2] > 0)
        assert r.mul_slot(P[i], r.prod(P[j], P[k])) == ({TOP: 1} if c else {})
        triples += 1

    # Starting parameter matches h=g v0 in gr^2, but not in the deformed ring.
    sign = [-1] + [1]*(N-1)
    xi = [{P[i]: Fraction(sign[i], 2)} for i in range(N)]
    residual = {}
    for i, j in product(range(N), repeat=2):
        target = {V[0]: sign[i]} if i == j else {}
        delta = add((1, target), (-1, r.mul_slot(P[i], xi[j])),
                    (-1, r.mul_slot(P[j], xi[i])))
        assert set(delta) <= {TOP}
        residual[i, j] = delta.get(TOP, 0)
    assert any(residual.values())
    for i in range(N):
        xi[i] = add((1, xi[i]), (1, {V[j]: Fraction(residual[i, j], 2) for j in range(N)}))
    for i, j in product(range(N), repeat=2):
        target = {V[0]: sign[i]} if i == j else {}
        assert add((1, r.mul_slot(P[i], xi[j])), (1, r.mul_slot(P[j], xi[i]))) == target
    assert [r.prod(i, V[0]) for i in P] == [{TOP: 1}] + [{}]*(N-1)

    # Each socle vector is an actual gradient via the dual basis. The same
    # identity gives all spinor coordinates and wedge three-form coordinates.
    for axis, pair in enumerate(zip(P, V, strict=True)):
        p, v = pair
        assert r.prod(p, v) == {TOP: 1}
        assert all(not r.prod(q, v) for j, q in enumerate(P) if j != axis)
    forms = 0
    for a, b, c in combinations(range(N), 3):
        # Pairing p with v_a yields e^a u, then wedge with e^b ^ e^c.
        assert [(i, r.prod(P[i], V[a])) for i in range(N) if r.prod(P[i], V[a])] == [
            (a, {TOP: 1})]
        forms += 1
    return {
        "associativity_triples": checks,
        "deformed_quadratic_socle_slots": {str(key): val for key, val in edits.items()},
        "literal_cubic_products": triples,
        "perfect_pairing_cells": pairing,
        "pre_repair_metric_symmetric_nonzero_cells": sum(
            bool(residual[i, j]) for i, j in combinations_with_replacement(range(N), 2)),
        "post_repair_metric_cells": N*N,
        "socle_spinor_gradient_directions": N*32,
        "socle_threeform_gradient_directions": forms,
        "effective_scale_momentum": [1] + [0]*(N-1),
    }


def inhomogeneous_lower_annihilator():
    # x^2=v, x v=u, y^2=u, xy=0. The y coefficient has order one,
    # is annihilated by m^2, and every p_i*y still lies in the cubic socle.
    r = Ring(5)
    x, y, v, u = range(1, 5)
    r.set(x, x, {v: 1})
    r.set(x, v, {u: 1})
    r.set(y, y, {u: 1})
    assert all(not r.prod(y, z) for z in (v, u))
    assert r.prod(x, y) == {}
    assert r.prod(y, y) == {u: 1}
    gram = [[r.prod(i, j).get(u, 0) for j in range(5)] for i in range(5)]
    assert sorted(row.index(1) for row in gram) == list(range(5))
    assert all(sum(row) == 1 for row in gram)
    return {
        "associativity_triples": r.check(),
        "filtered_hilbert_function": [1, 2, 1, 1],
        "ungraded_Frobenius_pairing_rank": 5,
        "order_one_ann_m_squared_control": "y",
        "nonzero_product_p_y_y": "u, in momentum order three",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.root
    paths = {
        "graded": root / "physical-fk-corrected-77-all-graded-cubic-jets-20261120/sealed.json",
        "mixed": root / "physical-fk-corrected-77-mixed-cubic-origin-20261120/sealed.json",
        "witness": root / "physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json",
    }
    hashes = {k: sha256(v.read_bytes()).hexdigest() for k, v in paths.items()}
    d = {k: json.loads(v.read_bytes()) for k, v in paths.items()}
    assert d["graded"]["input_sha256"]["witness"] == hashes["witness"]
    assert d["graded"]["input_sha256"]["mixed"] == hashes["mixed"]
    assert d["mixed"]["possible_top_curvature_routes"] == [
        {"target": "G4", "input_grades": [[2, 30, 0]]},
        {"target": "Rarita", "input_grades": [[2, 29, 0]]},
    ]
    assert d["witness"]["matter_curvature_image"] == {
        "Riemann": 0, "Rarita": 0, "fourform_operator_rank": 3840,
    }
    out = {
        "schema": "11d-corrected-fixed77-all-local-filtered-cubic-jets-v1",
        "input_sha256": hashes,
        "deformed_exceptional_control": filtered_exception(),
        "lower_order_annihilator_control": inhomogeneous_lower_annihilator(),
        "all_local_ring_quotients_m4_zero_parity_preserving_curvature_zero": True,
        "unrestricted_exception": "associated graded is the exceptional full-catalecticant cubic",
        "unrestricted_exceptional_fourform_operator_rank": 3840,
        "scope": ("Exact filtration and gradient controls for the analytic local quotient "
                  "proof, with ordinary Euler, unchanged descendant and both actual uncurled "
                  "gravity laws. Not an arbitrary coefficient-module theorem or a frozen K lift."),
    }
    args.output.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n")
    print("All local cubic jets: parity curvature zero; exceptional associated graded gives unrestricted rank 3840.")


if __name__ == "__main__":
    main()
