#!/usr/bin/env python3
"""Dense-tensor audit of the hook65 symmetric-orbit boost convention."""

import hashlib
import json
from pathlib import Path

import numpy as np

import p04_aux65_composition_screen as source
import p04_aux65_variance_canary as canary
import p04_aux_mixed_y_gauge_independent_audit as dense


ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "results/direct_splitting_p04_aux65_composition_20261031/variance_canary.json"
OUT = ROOT / "results/direct_splitting_p04_aux65_composition_20261031/variance_independent_audit.json"
ETA = np.array([-1] + [1] * 10, dtype=np.int64)
G = dense.G
I = np.eye(32, dtype=np.int64)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def y_ordered(order, alpha, a, b, p):
    result = np.zeros((11, 32), dtype=np.int64)
    for u in range(11):
        factors = {"a": G[a], "b": G[b], "p": G[p], "u": G[u]}
        word = I
        for letter in order:
            word = word @ factors[letter]
        result[u, :] = ETA[u] * ETA[a] * ETA[b] * word[:, alpha]
    return result


def y_symmetric(order, alpha, pair, p):
    a, b = pair
    result = y_ordered(order, alpha, a, b, p)
    if a != b:
        result += y_ordered(order, alpha, b, a, p)
    return result


def vector_matrix(a, b, dual):
    result = np.zeros((11, 11), dtype=np.int64)
    result[b, a] = -2 * (ETA[b] if dual else ETA[a])
    result[a, b] = 2 * (ETA[a] if dual else ETA[b])
    return result


def test_sample(alpha, pair, p, order):
    a, b = 0, 1
    output = y_symmetric(order, alpha, pair, p)
    spin = G[a] @ G[b]
    primal = vector_matrix(a, b, False)
    dual = vector_matrix(a, b, True)
    lhs = primal @ output + output @ spin.T
    rhs = np.zeros((11, 32), dtype=np.int64)
    for new_alpha in range(32):
        z = int(spin[new_alpha, alpha])
        if z:
            rhs += z * y_symmetric(order, new_alpha, pair, p)
    for new_p in range(11):
        z = int(primal[new_p, p])
        if z:
            rhs += z * y_symmetric(order, alpha, pair, new_p)

    # Act on the two ordered slots of the actual symmetric tensor
    # S_ab=e_a⊗e_b+e_b⊗e_a (a<b), S_aa=e_a⊗e_a.
    terms = [(pair[0], pair[1])]
    if pair[0] != pair[1]:
        terms.append((pair[1], pair[0]))
    auxiliary = np.zeros((11, 32), dtype=np.int64)
    naive_auxiliary = np.zeros((11, 32), dtype=np.int64)
    for i, j in terms:
        for new_i in range(11):
            z = int(dual[new_i, i])
            if z:
                auxiliary += z * y_ordered(order, alpha, new_i, j, p)
        for new_j in range(11):
            z = int(dual[new_j, j])
            if z:
                auxiliary += z * y_ordered(order, alpha, i, new_j, p)
    # Deliberately incorrect sorted-pair action used by the first canary.
    for pos in (0, 1):
        for new in range(11):
            z = int(dual[new, pair[pos]])
            if z:
                other = list(pair)
                other[pos] = new
                naive_auxiliary += z * y_symmetric(order, alpha, tuple(sorted(other)), p)
    rhs += auxiliary
    assert np.array_equal(lhs, rhs)
    saved = canary.Y(order, alpha, pair, p)
    reconstructed = {(u, s): int(output[u, s]) for u in range(11)
                     for s in range(32) if output[u, s]}
    assert saved == reconstructed
    assert canary.check_y(a, b, order, alpha, pair, p) is None
    difference = auxiliary - naive_auxiliary
    witness = next(((u, s, int(auxiliary[u, s]), int(naive_auxiliary[u, s]))
                    for u in range(11) for s in range(32) if difference[u, s]), None)
    return witness


def main():
    report = json.loads(TARGET.read_text())
    assert report["passed"] and report["checks"]["Y_sampled"] == 2640
    first = diagonal = None
    first_input = diagonal_input = None
    for order in (tuple(source.ORDERS[i]) for i in (0, 1, 2, 5, 10, 23)):
        for alpha in range(32):
            for p in range(11):
                if first is None:
                    first = test_sample(alpha, (0, 1), p, order)
                    if first is not None:
                        first_input = [alpha, [0, 1], p, list(order)]
                if diagonal is None:
                    diagonal = test_sample(alpha, (0, 0), p, order)
                    if diagonal is not None:
                        diagonal_input = [alpha, [0, 0], p, list(order)]
                if first is not None and diagonal is not None:
                    break
            if first is not None and diagonal is not None:
                break
        if first is not None and diagonal is not None:
            break
    assert first is not None and diagonal is not None
    # For the boost J01, offdiag S01 maps to -4S00-4S11, while the
    # sorted-pair action without orbit factors gives only -2 each.
    dual = vector_matrix(0, 1, True)
    assert dual[1, 0] == dual[0, 1] == -2
    order13 = tuple(source.ORDERS[13])
    order13_checks = []
    for alpha, pair, p in ((0, (0, 1), 0), (7, (0, 0), 1),
                           (13, (1, 2), 0), (21, (0, 1), 3)):
        witness = test_sample(alpha, pair, p, order13)
        order13_checks.append([alpha, list(pair), p, list(order13), witness])
    result = {
        "schema": "p04-aux65-variance-independent-audit-v1",
        "passed": True,
        "boost": [0, 1],
        "symmetric_pair_action": "S01 -> -4 S00 -4 S11; S00 -> -2 S01",
        "offdiagonal_dense_witness": first,
        "diagonal_dense_witness": diagonal,
        "offdiagonal_input": first_input,
        "diagonal_input": diagonal_input,
        "naive_sorted_pair_mutation_detected": True,
        "order13_dense_boost_checks": order13_checks,
        "scope": "Independent dense-gamma Y covariance check for J01 and symmetric-pair orbit normalization. Full J01 and all-generator source canary remains separately bound.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (TARGET, ROOT / "scripts/offshell11/p04_aux65_composition_screen.py")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), first, diagonal)


if __name__ == "__main__":
    main()
