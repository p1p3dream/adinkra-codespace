#!/usr/bin/env python3
"""Exact independent all-charge audit of the nine-source W1408 gauge kernel."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from p04_aux165_composition_screen import source_coefficients
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_three_source_lambda import gauge_sources
from p04_new_fermion1408_hook429_probe_v2 import C, G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_hook_form165_source_kernel.json"
OUT = BASE / "new_fermion1408_hook_form165_source_kernel_independent_audit.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_x1(epsilon, beta):
    out = {}
    for triple_index, got_beta, factor in source_coefficients(C, G, 1, 0, epsilon):
        if got_beta != beta:
            continue
        triple = list(itertools.combinations(range(11), 3))[triple_index]
        assert 0 not in triple
        for i in triple:
            a, b = (x for x in triple if x != i)
            permutation = (i, a, b)
            inversions = sum(permutation[j] > permutation[k]
                             for j in range(3) for k in range(j + 1, 3))
            out[i, a, b] = factor * (-1 if inversions & 1 else 1)
    return out


def rank_fraction(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    row = 0
    for col in range(len(a[0])):
        pivot = next((j for j in range(row, len(a)) if a[j][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        factor = a[row][col]
        a[row] = [x / factor for x in a[row]]
        for j in range(len(a)):
            if j != row and a[j][col]:
                factor = a[j][col]
                a[j] = [x - factor * y for x, y in zip(a[j], a[row])]
        row += 1
        if row == len(a):
            break
    return row


def main():
    expected = json.loads(PRODUCER.read_text())
    structural = [[Fraction(x) for x in row]
                  for row in expected["four_structural_kernel_generators"]]
    assert len(structural) == 4 and rank_fraction(structural) == 4
    witness = {(x["new_charge"], x["gauge_spinor"], x["X_charge"],
                tuple(x["W_coordinate"])): [Fraction(y) for y in x["values"]]
               for x in expected["independent_row_witnesses"]}
    assert len(witness) == 5 and rank_fraction(list(witness.values())) == 5
    cached_triples = list(itertools.combinations(range(11), 3))
    assert len(cached_triples) == 165
    seen = {}
    inputs = 0
    rows = 0
    nonzero_source_pairs = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, form0 = gauge_sources(epsilon, beta)
            form1 = independent_x1(epsilon, beta)
            nonzero_source_pairs += bool(hook or form0 or form1)
            for charge in range(32):
                maps = (source_maps(hook, {}, charge)[:3]
                        + source_maps(form0, {}, charge)[:3]
                        + source_maps(form1, {}, charge)[:3])
                inputs += 1
                keys = set().union(*(set(m) for m in maps))
                rows += len(keys)
                for key in keys:
                    v = [m.get(key, 0) for m in maps]
                    for line in structural:
                        assert sum(x * y for x, y in zip(line, v)) == 0
                    label = (charge, epsilon, beta, key)
                    if label in witness:
                        assert v == witness[label]
                        seen[label] = True
    assert inputs == 32768 and rows == expected["all_W_coordinate_rows"]
    assert len(seen) == len(witness)
    result = {
        "schema": "p04-new-fermion1408-nine-source-independent-audit-v1",
        "passed": True,
        "all_charge_gauge_inputs": inputs,
        "all_W_rows": rows,
        "exact_rank_lower": rank_fraction(list(witness.values())),
        "exact_rank_upper_from_four_kernel_lines": 5,
        "exact_kernel_dimension": 4,
        "independently_derived_X1_from_canonical_165_embedding": True,
        "nonzero_source_pairs": nonzero_source_pairs,
        "all_four_structural_kernel_lines_zero_on_every_row": True,
        "producer_sha256": digest(PRODUCER),
        "scope": "Complete strict p=e0 nine-channel source-annihilation kernel only. Other source Hom channels, return gauge graph, full Q closure and off-shell action remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, digest(OUT))


if __name__ == "__main__":
    main()
