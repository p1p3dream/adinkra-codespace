#!/usr/bin/env python3
"""Independent compact-pairing proof of nonzero transverse 10002 projection."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from p06_grade22_q2_20010_transverse_independent_audit import (
    ROOT, BASE, LABELS, simple_raising,
)
from p04_aux_all11_gauge_linear_independent_audit import insert

OUT = BASE / "actual-image-curvature-fourform-grade22-q2-10002-transverse-independent-audit.json"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def weight(index):
    value = LABELS[index]
    return tuple(2 if value == k else -2 if value == -k else 0
                 for k in range(1, 6))

def action(column, operator):
    a, b, wedge = column
    out = defaultdict(int)
    for slot, old in enumerate((a, b)):
        for new in range(11):
            z = int(operator[new, old])
            if z:
                pair = [a, b]
                pair[slot] = new
                out[min(pair), max(pair), wedge] += z
    for slot, old in enumerate(wedge):
        for new in range(11):
            z = int(operator[new, old])
            if not z:
                continue
            indices = list(wedge)
            indices[slot] = new
            if len(set(indices)) < 4:
                continue
            parity = -1 if sum(indices[i] > indices[j]
                               for i in range(4) for j in range(i + 1, 4)) % 2 else 1
            out[a, b, tuple(sorted(indices))] += z * parity
    return {k: v for k, v in out.items() if v}

def apply(state, operator):
    out = defaultdict(int)
    for column, value in state.items():
        for target, z in action(column, operator).items():
            out[target] += value * z
    return {k: v for k, v in out.items() if v}

def main():
    roots = [simple_raising(i) for i in range(5)]
    e1 = roots[4]
    for i in (3, 2, 1, 0):
        e1 = roots[i] @ e1 - e1 @ roots[i]
    e5 = roots[4]
    z = LABELS.index(0)
    A = tuple(LABELS.index(i) for i in (1, 2, 3, 4))
    initial = {(z, z, A): 1}
    twice = apply(apply(initial, e5), e1)
    desired = (LABELS.index(1), LABELS.index(5), A)
    assert twice == {desired: 8}

    target_weight = (4, 2, 2, 2, 2)
    columns = [(a, b, J) for a in range(11) for b in range(a, 11)
               for J in itertools.combinations(range(11), 4)
               if tuple(weight(a)[k] + weight(b)[k]
                        + sum(weight(j)[k] for j in J) for k in range(5)) == target_weight]
    expected = [
        (0, 0, (1, 2, 3, 4)),
        (0, 1, (0, 2, 3, 4)),
        (0, 2, (0, 1, 3, 4)),
        (0, 3, (0, 1, 2, 4)),
        (0, 4, (0, 1, 2, 3)),
    ]
    assert columns == expected and desired == columns[-1]
    rows = []
    for root in roots:
        images = [action(column, root) for column in columns]
        keys = sorted(set().union(*(set(d) for d in images)))
        rows += [[d.get(key, 0) for d in images] for key in keys]
    basis = {}
    for row in rows:
        insert(row, basis)
    assert len(basis) == 4
    highest = (1, -1, 1, -1, 1)
    assert all(sum(x * y for x, y in zip(row, highest)) == 0 for row in rows)
    # Under the positive compact Hermitian form the five distinct tensor
    # monomials are orthogonal. The E_e1 E_e5 result has coefficient 8 on
    # the last monomial, while the unique highest line has coefficient 1.
    # Their pairing is 8 times a strictly positive monomial norm.
    assert twice[desired] * highest[-1] == 8
    receipt = {
        "schema": "p06-grade22-q2-10002-transverse-independent-audit-v1",
        "passed": True,
        "source": "p=z, A=v1 wedge v2 wedge v3 wedge v4",
        "double_raise": "E_e1 E_e5 (z^2 tensor A)=8 (v1 v5 tensor A)",
        "double_raise_coefficient": 8,
        "10002_weight_columns": [[a, b, list(J)] for a, b, J in columns],
        "highest_raising_rank": len(basis),
        "unique_highest_vector": list(highest),
        "compact_pairing": "8 times the positive norm of the last tensor monomial",
        "conclusion": "The transverse source has nonzero projection onto the unique 10002 domain summand.",
        "scope": "Exact domain projection at nonnull momentum; target embedding, constraints, selector, and off-shell presentation remain separate.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))

if __name__ == "__main__":
    main()
