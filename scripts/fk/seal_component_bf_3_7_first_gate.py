#!/usr/bin/env python3
"""Exact local controls for the proposed 11D even 3/7-form BF auxiliary pair."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import D, sha
from seal_frozen_opposite_pair_membership import elimination

AXES = tuple(range(D))
BASIS = [list(combinations(AXES, r)) for r in range(D+1)]
PRIME = 257


def sign(word):
    return (-1)**sum(word[i] > word[j] for i in range(len(word)) for j in range(i+1, len(word)))


def wedge(r):
    """Return the D coefficient matrices of p wedge, source exterior degree r."""
    source, target = BASIS[r:r+2]
    idx = {word: k for k, word in enumerate(target)}
    out = np.zeros((D, len(target), len(source)), dtype=np.int64)
    for axis in AXES:
        for j, word in enumerate(source):
            if axis not in word:
                out[axis, idx[tuple(sorted((axis, *word)))], j] = sign((axis, *word))
    return out


def cross():
    d = np.zeros((D, len(BASIS[3]), len(BASIS[7])), dtype=np.int64)
    idx3 = {word: k for k, word in enumerate(BASIS[3])}
    for a in AXES:
        for j, word in enumerate(BASIS[7]):
            if a not in word:
                left = tuple(i for i in AXES if i != a and i not in word)
                d[a, idx3[left], j] = sign((*left, a, *word))
    return d


def quadratic_zero(a, b):
    """All monomial coefficients of a(p) b(p), both factors linear."""
    pairs = list(combinations_with_replacement(AXES, 2))
    cells = 0
    for i, j in pairs:
        # Dyadic exact: each input is an integer at most one, and these short dot
        # products have no cancellation additions above 2**53.
        v = a[i].astype(np.float64) @ b[j].astype(np.float64)
        if i != j:
            v += a[j].astype(np.float64) @ b[i].astype(np.float64)
        assert not v.any(), (i, j)
        cells += v.size
    return cells


def rank(a):
    return len(elimination(a % PRIME, PRIME)[1])


def seal(ledger):
    archived = json.loads(ledger.read_bytes())
    witness = archived["euler_class_nonzero_quotient_cell"]
    assert witness == {"charge_pair": [0, 0], "momentum_axis": 0, "output_coordinate": 33,
                       "input_coordinate": 33, "J9_E_value": -108, "denominator": 54,
                       "polynomial_gauge_output_forced_zero": True}
    d = cross()
    g3, g7 = wedge(2), wedge(6)
    noether = quadratic_zero(d, g7)+quadratic_zero(-d.transpose(0, 2, 1), g3)
    # Exact nonzero lower rank bounds modulo PRIME, with Noether giving the
    # corresponding characteristic-zero upper kinetic rank bounds.
    sample = {}
    for mode, g, h, kinetic in [("timelike", g3[0], g7[0], d[0]),
                                ("null", g3[0]+g3[1], g7[0]+g7[1], d[0]+d[1])]:
        assert (rank(g), rank(h), rank(kinetic)) == (45, 210, 120)
        sample[mode] = {"gauge_ranks": [45, 210], "kinetic_rank": 240,
                        "on_shell_mod_gauge_dimensions": 0}
    # Every basis form is a gauge image along any axis in its support, and
    # is outside the coordinate kinetic kernel along any axis not in it.
    gauge_count = 0
    for r, gm in [(3, g3), (7, g7)]:
        for j, word in enumerate(BASIS[r]):
            for axis in AXES:
                assert bool(np.any(gm[axis, j])) == (axis in word)
                gauge_count += 1
    bad = d.copy()
    i, j = np.argwhere(bad[0])[0]
    bad[0, i, j] *= -1
    axis = BASIS[7][j][0]
    assert np.count_nonzero(bad[0] @ g7[axis]+bad[axis] @ g7[0])
    return {
        "schema": "11d-3-7-form-even-BF-auxiliary-first-gate-v1",
        "input_action_receipt_sha256": sha(ledger),
        "field_dimensions": [165, 330],
        "polynomial_noether_coefficients_checked": noether,
        "coordinate_gauge_support_checks": gauge_count,
        "exact_rank_lower_bound_prime": PRIME,
        "rank_samples": sample,
        "wrong_BF_entry_detected": True,
        "old_fermion_OO_degree_one_quotient_cell": witness,
        "role": "input and sample checks for symbolic nonzero-momentum and coupling proofs",
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = seal(args.ledger)
    with args.output.open("x") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")
    print(result["polynomial_noether_coefficients_checked"], result["rank_samples"])
