#!/usr/bin/env python3
"""Bounded fixed-charge hook429 YU rank, not the full auxiliary quotient rank."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from certify_charge_channel_basis import product
from p04_aux429_projector import H
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G, hook_return

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_hook_fixed_rank.json"
COORDS = [(i, a, b) for i in range(11)
          for a, b in itertools.combinations(range(11), 2)]
COORD_INDEX = {key: row for row, key in enumerate(COORDS)}


def pair_delta(a, b, c, d):
    return int((a, b) == (c, d)) - int((a, b) == (d, c))


def projected_hook_basis(v, c, d):
    out = {}
    for i, a, b in COORDS:
        value = (20 * ETA[v] * (i == v) * pair_delta(a, b, c, d)
                 - 10 * ETA[v] * (a == v) * pair_delta(b, i, c, d)
                 - 10 * ETA[v] * (b == v) * pair_delta(i, a, c, d))
        if i == a:
            value -= 3 * ETA[i] * pair_delta(v, b, c, d)
        if i == b:
            value += 3 * ETA[i] * pair_delta(v, a, c, d)
        if value:
            out[i, a, b] = value
    return out


PAIR_BY_VECTOR = []
for i in range(11):
    word = product(C, G[i])
    matches = [(spin, sign) for spin, (charge, sign) in enumerate(word)
               if charge == 0]
    assert len(matches) == 1
    PAIR_BY_VECTOR.append(matches[0])


def return_full(w):
    def val(a, b, spin):
        if a == b:
            return 0
        return w.get((a, b, spin), 0) if a < b else -w.get((b, a, spin), 0)

    def raw(i, a, b):
        spin, sign = PAIR_BY_VECTOR[i]
        return sign * ETA[a] * ETA[b] * val(a, b, spin)

    trace = [sum(ETA[j] * raw(j, j, k) for j in range(11))
             for k in range(11)]
    out = {}
    for i, a, b in COORDS:
        value = 20 * raw(i, a, b) - 10 * raw(a, b, i) - 10 * raw(b, i, a)
        if i == a:
            value -= 3 * ETA[i] * trace[b]
        if i == b:
            value += 3 * ETA[i] * trace[a]
        if value:
            out[i, a, b] = value
    return out


def modular_rank(matrix, p):
    a = matrix.copy() % p
    rows, cols = a.shape
    rank = 0
    for c in range(cols):
        if rank == rows:
            break
        options = np.flatnonzero(a[rank:, c])
        if not len(options):
            continue
        pivot = rank + int(options[0])
        if pivot != rank:
            a[[rank, pivot]] = a[[pivot, rank]]
        a[rank, c:] = (a[rank, c:] * pow(int(a[rank, c]), -1, p)) % p
        active = np.flatnonzero(a[rank + 1:, c]) + rank + 1
        if len(active):
            a[active, c:] = (a[active, c:] -
                             a[active, c, None] * a[rank, c:]) % p
        rank += 1
    return rank


def exact_rank(matrix):
    """Sparse rational RREF on columns, with no modular upper-bound inference."""
    basis = {}
    for col in range(matrix.shape[1]):
        column = matrix[:, col]
        nz = np.flatnonzero(column)
        vector = {int(row): Fraction(int(column[row])) for row in nz}
        for pivot in sorted(basis):
            factor = vector.get(pivot, 0)
            if factor:
                for row, value in basis[pivot].items():
                    updated = vector.get(row, 0) - factor * value
                    if updated:
                        vector[row] = updated
                    else:
                        vector.pop(row, None)
        if vector:
            pivot = min(vector)
            scale = vector[pivot]
            vector = {row: value / scale for row, value in vector.items()}
            for old in basis.values():
                factor = old.get(pivot, 0)
                if factor:
                    for row, value in vector.items():
                        updated = old.get(row, 0) - factor * value
                        if updated:
                            old[row] = updated
                        else:
                            old.pop(row, None)
            basis[pivot] = vector
    return len(basis)


def hook_relations(matrix):
    def row(i, a, b):
        if a == b:
            return np.zeros(matrix.shape[1], dtype=np.int64)
        sign = 1 if a < b else -1
        return sign * matrix[COORD_INDEX[i, min(a, b), max(a, b)]]

    cyclic = 0
    for i, a, b in itertools.combinations(range(11), 3):
        assert not np.any(row(i, a, b) + row(a, b, i) + row(b, i, a))
        cyclic += 1
    trace = 0
    for k in range(11):
        total = sum((ETA[i] * row(i, i, k) for i in range(11)),
                    np.zeros(matrix.shape[1], dtype=np.int64))
        assert not np.any(total)
        trace += 1
    return cyclic, trace


def main():
    assert len(COORDS) == 605
    # Source basis spans the full 429 hook irrep, not merely the 352
    # directions reached by the old vector-spinor coupling.
    source = np.zeros((605, 605), dtype=np.int64)
    new = np.zeros((605, 605), dtype=np.int64)
    max_abs = 0
    for col, (v, c, d) in enumerate(COORDS):
        hook = projected_hook_basis(v, c, d)
        for row, key in enumerate(COORDS):
            source[row, col] = hook.get(key, 0)
        h1, h2, h3, _ = source_maps(hook, {})
        w = {key: h1.get(key, 0) - h2.get(key, 0) + h3.get(key, 0)
             for key in set(h1) | set(h2) | set(h3)}
        w = {key: value for key, value in w.items() if value}
        target = return_full(w)
        for row, key in enumerate(COORDS):
            value = Fraction(target.get(key, 0)) * 180
            assert value.denominator == 1
            integer = int(value)
            new[row, col] = integer
            max_abs = max(max_abs, abs(integer))
        for i, a, b in ((0, 1, 2), (2, 0, 3), (7, 1, 10)):
            assert target.get((i, min(a, b), max(a, b)), 0) == hook_return(
                w, 0, i, a, b) * (1 if a < b else -1)
    old = np.zeros((605, 352), dtype=np.int64)
    for col, (v, spin) in enumerate(itertools.product(range(11), range(32))):
        for row, (i, a, b) in enumerate(COORDS):
            old[row, col] = H(i, a, b, v, spin).get(0, 0)
    gauge = np.zeros((605, 1024), dtype=np.int64)
    for epsilon in range(32):
        for row, (i, a, b) in enumerate(COORDS):
            entries = H(i, a, b, 0, epsilon)
            for beta, value in entries.items():
                gauge[row, epsilon * 32 + beta] = value
    old_plus_gauge = np.concatenate((old, gauge), axis=1)
    augmented = np.concatenate((old, gauge, new), axis=1)
    relation_checks = {
        "source": hook_relations(source),
        "new": hook_relations(new),
        "old": hook_relations(old),
        "gauge": hook_relations(gauge),
    }
    ranks = {}
    for p in (65521, 65519):
        ranks[str(p)] = {
            "projected_hook_source": modular_rank(source, p),
            "new_Y0_U0_hook": modular_rank(new, p),
            "old_X0_hook": modular_rank(old, p),
            "joint_KA_hook_projection": modular_rank(gauge, p),
            "old_X0_plus_KA_hook": modular_rank(old_plus_gauge, p),
            "old_X0_plus_KA_plus_new_hook": modular_rank(augmented, p),
        }
    exact = {
        "projected_hook_source": exact_rank(source),
        "new_Y0_U0_hook": exact_rank(new),
        "old_X0_hook": exact_rank(old),
        "joint_KA_hook_projection": exact_rank(gauge),
        "old_X0_plus_KA_hook": exact_rank(old_plus_gauge),
        "old_X0_plus_KA_plus_new_hook": exact_rank(augmented),
    }
    assert all(row == exact for row in ranks.values())
    assert all(v["projected_hook_source"] == 429 and v["old_X0_hook"] == 243
               for v in ranks.values())
    increment = exact["old_X0_plus_KA_plus_new_hook"] - exact["old_X0_plus_KA_hook"]
    assert increment == 156
    result = {
        "passed": True,
        "momentum": "e0",
        "new_charge": 0,
        "return_charge": 0,
        "ambient_hook_coordinate_rows": 605,
        "projected_hook_basis_columns": 605,
        "new_matrix_scale": 180,
        "new_matrix_max_abs_integer": max_abs,
        "matrix_nonzero_cells": int(np.count_nonzero(new)),
        "hook_cyclic_and_trace_relation_counts": relation_checks,
        "two_prime_ranks": ranks,
        "exact_rational_ranks": exact,
        "new_fixed_pair_quotient_directions_beyond_old_F_and_KA_at_least": increment,
        "scope": "Fixed alpha=beta=0 hook429 projection rank relative to old X0 and displayed K_A. Exact rational rank increment 156 proves new quotient image directions not factorizable through the old fermion field for this pair. It is not an A-to-A closure or global off-shell completion.",
        "input_sha256": {
            "source_descent": hashlib.sha256((BASE / "new_fermion1408_hook3_source_descent.json").read_bytes()).hexdigest()
        },
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(ranks, result["matrix_nonzero_cells"], max_abs)


if __name__ == "__main__":
    main()
