#!/usr/bin/env python3
"""Independent exact rank replay for the fixed-charge W1408 hook map."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_new_fermion1408_hook_fixed_rank as source
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_hook_fixed_rank.json"
OUT = BASE / "new_fermion1408_hook_fixed_rank_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def modular_rank(columns: list[dict[int, int]], prime: int) -> int:
    """Sparse column echelon, distinct from the producer's dense row kernel."""
    pivots: dict[int, dict[int, int]] = {}
    for original in columns:
        vector = {row: value % prime for row, value in original.items() if value % prime}
        while vector:
            pivot = min(vector)
            old = pivots.get(pivot)
            if old is None:
                inverse = pow(vector[pivot], -1, prime)
                pivots[pivot] = {row: value * inverse % prime for row, value in vector.items()}
                break
            factor = vector[pivot]
            for row, value in old.items():
                updated = (vector.get(row, 0) - factor * value) % prime
                if updated:
                    vector[row] = updated
                else:
                    vector.pop(row, None)
    return len(pivots)


def rational_rank(columns: list[dict[int, int]]) -> int:
    """Forward sparse QQ elimination, no producer back-reduction or modular lift."""
    pivots: dict[int, dict[int, Fraction]] = {}
    for original in columns:
        vector = {row: Fraction(value) for row, value in original.items() if value}
        while vector:
            pivot = min(vector)
            old = pivots.get(pivot)
            if old is None:
                inverse = 1 / vector[pivot]
                pivots[pivot] = {row: value * inverse for row, value in vector.items()}
                break
            factor = vector[pivot]
            for row, value in old.items():
                updated = vector.get(row, 0) - factor * value
                if updated:
                    vector[row] = updated
                else:
                    vector.pop(row, None)
    return len(pivots)


def hook_relations(columns: list[dict[int, int]]) -> tuple[int, int]:
    index = source.COORD_INDEX
    def value(column, i, a, b):
        if a == b:
            return 0
        return (1 if a < b else -1) * column.get(index[i, min(a, b), max(a, b)], 0)
    triples = tuple(itertools.combinations(range(11), 3))
    for column in columns:
        for i, a, b in triples:
            assert value(column, i, a, b) + value(column, a, b, i) + value(column, b, i, a) == 0
        for k in range(11):
            assert sum(source.ETA[i] * value(column, i, i, k) for i in range(11)) == 0
    return len(triples), 11


def main() -> None:
    expected = json.loads(PRODUCER.read_text())
    assert expected["passed"]
    coordinates = source.COORDS
    assert len(coordinates) == 605
    old = []
    for v, spin in itertools.product(range(11), range(32)):
        col = {row: value for row, (i, a, b) in enumerate(coordinates)
               if (value := H(i, a, b, v, spin).get(0, 0))}
        old.append(col)
    gauge = [dict() for _ in range(1024)]
    for epsilon in range(32):
        for row, (i, a, b) in enumerate(coordinates):
            for beta, value in H(i, a, b, 0, epsilon).items():
                gauge[epsilon * 32 + beta][row] = value
    new = []
    max_abs = 0
    nonzero = 0
    for v, c, d in coordinates:
        hook = source.projected_hook_basis(v, c, d)
        h1, h2, h3, _ = source_maps(hook, {})
        w = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
             for key in set(h1) | set(h2) | set(h3)}
        w = {key: value for key, value in w.items() if value}
        projected = source.return_full(w)
        col = {}
        for row, key in enumerate(coordinates):
            if key in projected:
                value = Fraction(projected[key]) * 180
                assert value.denominator == 1
                col[row] = int(value)
                max_abs = max(max_abs, abs(int(value)))
        nonzero += len(col)
        new.append(col)
    assert nonzero == expected["matrix_nonzero_cells"] == 3143
    assert max_abs == expected["new_matrix_max_abs_integer"] == 259200
    old_gauge = old + gauge
    all_columns = old_gauge + new
    exact_relation_counts = {
        "old": hook_relations(old),
        "gauge": hook_relations(gauge),
        "new": hook_relations(new),
    }
    ranks = {}
    for prime in (65537, 65539):
        ranks[str(prime)] = {
            "old_X0": modular_rank(old, prime),
            "joint_KA": modular_rank(gauge, prime),
            "old_plus_KA": modular_rank(old_gauge, prime),
            "new_YU": modular_rank(new, prime),
            "augmented": modular_rank(all_columns, prime),
        }
    assert all(row == {"old_X0": 243, "joint_KA": 55,
                       "old_plus_KA": 273, "new_YU": 374,
                       "augmented": 429} for row in ranks.values())
    exact_old_gauge = rational_rank(old_gauge)
    assert exact_old_gauge == 273
    # All columns satisfy the 165 cyclic and 11 trace hook identities.
    # The hook representation dimension is 429, so modular rank 429 is
    # already an exact characteristic-zero rank-429 certificate.
    assert exact_relation_counts == {name: (165, 11) for name in ("old", "gauge", "new")}
    assert expected["exact_rational_ranks"]["projected_hook_source"] == 429
    report = {
        "schema": "p04-new-fermion1408-hook-fixed-rank-independent-audit-v1",
        "passed": True,
        "matrix_nonzero_cells": nonzero,
        "max_abs_integer": max_abs,
        "two_new_prime_ranks": ranks,
        "independent_exact_rational_old_plus_KA_rank": exact_old_gauge,
        "independent_hook_cyclic_and_trace_counts": exact_relation_counts,
        "analytic_augmented_rank_upper": 429,
        "augmented_rank": 429,
        "new_quotient_directions_at_fixed_pair": 156,
        "producer_sha256": sha(PRODUCER),
        "scope": "Fixed momentum p=e0 and charge pair alpha=beta=0, on the 429 hook projection. Independent sparse rational upper rank for old+K_A and two fresh modular lower ranks for augmented; Young/trace hook dimension429 supplies exact augmented upper. This does not prove A-to-A closure or an off-shell formulation."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
