#!/usr/bin/env python3
"""Complete compressed lowering-word coordinate maps for both theta16 00100 seeds."""

import hashlib
import json
from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
V = [1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1]
triples = list(combinations(range(11), 3))
index = {triple: i for i, triple in enumerate(triples)}


def step_vector(i, root):
    k, v = root + 1, V[i]
    if root < 4:
        if v == k:
            return V.index(k + 1), 1
        if v == -(k + 1):
            return V.index(-k), -1
    else:
        if v == 5:
            return V.index(0), 1
        if v == 0:
            return V.index(-5), -2
    return None


def lower_field(vector, root):
    out = defaultdict(Fraction)
    for col, coeff in vector.items():
        triple = triples[col]
        for j in range(3):
            step = step_vector(triple[j], root)
            if step is None:
                continue
            new_index, scalar = step
            changed = list(triple)
            changed[j] = new_index
            if len(set(changed)) < 3:
                continue
            sign = -1 if sum(changed[a] > changed[b] for a in range(3) for b in range(a + 1, 3)) & 1 else 1
            out[index[tuple(sorted(changed))]] += coeff * scalar * sign
    return {k: v for k, v in out.items() if v}


def combine(left, right, factor=1):
    out = defaultdict(Fraction, left)
    for k, value in right.items():
        out[k] -= factor * value
    return {k: v for k, v in out.items() if v}


highest = index[(0, 1, 2)]
basis = {highest: ({highest: Fraction(1)}, {(): Fraction(1)})}
queue = deque([highest])
relation_count = 0
while queue:
    pivot = queue.popleft()
    field, words = basis[pivot]
    for root in range(5):
        candidate = lower_field(field, root)
        expression = {(root,) + word: value for word, value in words.items()}
        while candidate:
            key = min(candidate)
            if key not in basis:
                break
            factor = candidate[key]
            candidate = combine(candidate, basis[key][0], factor)
            expression = combine(expression, basis[key][1], factor)
        if not candidate:
            if expression:
                relation_count += 1
            continue
        key, coefficient = min(candidate), candidate[min(candidate)]
        candidate = {k: v / coefficient for k, v in candidate.items()}
        expression = {k: v / coefficient for k, v in expression.items()}
        basis[key] = candidate, expression
        queue.append(key)
assert len(basis) == 165

coordinate_words = {}
for p in reversed(range(165)):
    field, expression = basis[p]
    assert field[p] == 1 and all(q >= p for q in field)
    for q, coefficient in field.items():
        if q != p:
            expression = combine(expression, coordinate_words[q], coefficient)
    coordinate_words[p] = expression

payload = {
    "schema": "p06-a3-two-copy-lazy-pbw-v1",
    "vector_basis": V,
    "field_basis": "lexicographic triples of vector_basis",
    "highest_field_column": highest,
    "source_highest_fixtures": [
        "data/eleven_dimensional_spinor_bridge/level16_00100_highest_weight_kernel_1.i16le",
        "data/eleven_dimensional_spinor_bridge/level16_00100_highest_weight_kernel_2.i16le",
    ],
    "field_columns": [
        [[list(word), value.numerator, value.denominator] for word, value in sorted(coordinate_words[p].items())]
        for p in range(165)
    ],
}
path = OUT / "actual-image-a3-two-copy-lazy-pbw.json"
raw = (json.dumps(payload, sort_keys=True, separators=(",", ":")) + "\n").encode()
path.write_bytes(raw)
receipt = {
    "schema": "p06-a3-two-copy-lazy-pbw-receipt-v1",
    "column_count": 165,
    "max_lowering_depth": max(len(word) for expression in coordinate_words.values() for word in expression),
    "total_pbw_terms": sum(map(len, coordinate_words.values())),
    "max_pbw_terms_per_column": max(map(len, coordinate_words.values())),
    "field_pbw_relations_discarded": relation_count,
    "sha256": hashlib.sha256(raw).hexdigest(),
    "scope": "A complete exact coordinate-map recipe from each sealed theta16 highest seed. Materialized source columns and old physical-coordinate gauge join remain separate.",
}
(OUT / "actual-image-a3-two-copy-lazy-pbw-receipt.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(json.dumps(receipt, indent=2, sort_keys=True))
