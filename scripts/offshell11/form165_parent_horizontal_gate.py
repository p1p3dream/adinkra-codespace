#!/usr/bin/env python3
"""Finite null-horizontal screen for the new 165-valued three-form parent."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import pairing

OUT = ROOT / "results/direct_splitting_form165_horizontal_20261031/receipt.json"
CONVENTION = ROOT / "docs/constrained-construction-global-superspin-selector-independent-audit-20260913.md"
CONVENTION_SHA = "e2c696a4c9c659edcfbc7a25f01966ba235933a66602b1d6be8deb400a8fab4a"


def rank_mod(rows, prime):
    a = [[int(x) % prime for x in row] for row in rows]
    rank = 0
    pivots = []
    for col in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], -1, prime)
        for j in range(col, len(a[0])):
            a[rank][j] = a[rank][j] * inv % prime
        for i in range(rank + 1, len(a)):
            factor = a[i][col]
            if factor:
                for j in range(col, len(a[0])):
                    a[i][j] = (a[i][j] - factor * a[rank][j]) % prime
        pivots.append(col)
        rank += 1
        if rank == len(a[0]):
            break
    return rank, pivots


def operator_column(coefficients, state):
    out = {}
    for (i, j), coefficient in coefficients:
        first, middle = cd.g_act(j - 16, state)
        second, target = cd.g_act(i - 16, middle)
        if first * second:
            out[target] = out.get(target, 0) + coefficient * first * second
        metric, degree = pairing(i, j)
        if degree:
            raise AssertionError("active Clifford metric carries s")
        if metric:
            out[state] = out.get(state, 0) - coefficient * metric
    return {key: value for key, value in out.items() if value}


def joint_image_rank(rows, pairs, prime):
    basis = {}
    checks = 0
    for row in rows:
        coefficients = [(pair, value) for pair, value in zip(pairs, row) if value]
        if not coefficients:
            continue
        for state in range(256):
            vector = {key: value % prime for key, value in operator_column(coefficients, state).items()
                      if value % prime}
            checks += 1
            while vector:
                pivot = min(vector)
                if pivot not in basis:
                    inv = pow(vector[pivot], -1, prime)
                    basis[pivot] = {key: value * inv % prime for key, value in vector.items()}
                    break
                factor = vector[pivot]
                for key, value in basis[pivot].items():
                    new = (vector.get(key, 0) - factor * value) % prime
                    if new:
                        vector[key] = new
                    else:
                        vector.pop(key, None)
            if len(basis) == 256:
                return 256, checks
    return len(basis), checks


def main():
    if hashlib.sha256(cd.GAMMA.read_bytes()).hexdigest() != cd.GAMMA_SHA:
        raise AssertionError("bound 11D gamma drift")
    if hashlib.sha256(CONVENTION.read_bytes()).hexdigest() != CONVENTION_SHA:
        raise AssertionError("three-form bilinear convention drift")
    blob = cd.GAMMA.read_bytes()
    g = np.array(struct.unpack_from("<11264h", blob, 72), dtype=np.int64).reshape(11, 32, 32)
    h = [g[0]]
    h.extend(g[a] + g[a + 5] for a in range(1, 6))
    h.extend(g[a - 5] - g[a] for a in range(6, 11))
    eta = [1] * 6 + [-1] * 5
    lower = [eta[a] * h[a] for a in range(11)]
    identity = np.eye(32, dtype=np.int64)
    clifford_checks = 0
    for a in range(11):
        for b in range(11):
            want = 2 * eta[a] * identity if a == b else np.zeros((32, 32), dtype=np.int64)
            if not np.array_equal(lower[a] @ lower[b] + lower[b] @ lower[a], want):
                raise AssertionError(f"physical Clifford convention {a},{b}")
            clifford_checks += 1024
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    if not np.array_equal(charge.T, -charge) or not np.array_equal(charge @ charge, -identity):
        raise AssertionError("charge form")
    pairs = list(itertools.combinations(range(16, 32), 2))
    rows = []
    nonzero_84 = nonzero_36 = 0
    antisym_checks = 0
    mutation_detected = False
    for a, b, c in itertools.combinations(range(11), 3):
        # D labels are contragredient. C Gamma3, not Gamma3 C, is the
        # covariant exterior-two D symbol. The latter is the Q-side form.
        bilinear = charge @ lower[a] @ lower[b] @ lower[c]
        if not np.array_equal(bilinear.T, -bilinear):
            raise AssertionError("Gamma_abc C not antisymmetric")
        if not mutation_detected and np.any(bilinear):
            mutated = bilinear.copy()
            mutated[16, 17] += 1
            mutation_detected = not np.array_equal(mutated.T, -mutated)
        antisym_checks += 1024
        active = bilinear[16:32, 16:32]
        if a == 1 or b == 1 or c == 1:
            nonzero_36 += int(np.any(active))
        if a not in (1, 6) and b not in (1, 6) and c not in (1, 6):
            nonzero_84 += int(np.any(active))
        rows.append([int(active[i - 16, j - 16]) for i, j in pairs])
    if len(rows) != 165 or len(pairs) != 120:
        raise AssertionError("three-form / active bivector dimensions")
    ranks = {str(p): rank_mod(rows, p)[0] for p in (65521, 65537)}
    if ranks != {"65521": 36, "65537": 36}:
        raise AssertionError(f"horizontal three-form bilinear unexpected rank {ranks}")
    if nonzero_84 != 0 or nonzero_36 != 36:
        raise AssertionError("unexpected little-group channel support")
    image = {str(p): joint_image_rank(rows, pairs, p) for p in (65521, 65537)}
    if any(rank != 256 for rank, _ in image.values()):
        raise AssertionError(f"horizontal joint image not full: {image}")
    # A one-entry gamma3 mutation must destroy the antisymmetry certificate.
    if not mutation_detected:
        raise AssertionError("coefficient mutation")
    report = {
        "schema": "direct-splitting-threeform165-horizontal-parent-gate-v1",
        "passed": True,
        "parent": "Lambda3(V) tensor U, with L_C(C,u)=(C Gamma_abc)_[ij] W(D_i wedge D_j) C^abc u",
        "gamma_sha256": cd.GAMMA_SHA,
        "convention_sha256": CONVENTION_SHA,
        "physical_clifford_entry_checks": clifford_checks,
        "threeform_antisymmetry_entry_checks": antisym_checks,
        "horizontal_coefficient_matrix_shape": [165, 120],
        "rank_mod_two_primes": ranks,
        "nonzero_84_coordinate_operators": nonzero_84,
        "nonzero_null_leg_36_coordinate_operators": nonzero_36,
        "horizontal_joint_left_image_rank_mod_two_primes": image,
        "one_coefficient_mutation_detected": mutation_detected,
        "conclusion": "Only the Spin9 36 horizontal bivector channel survives, not the 84. Nevertheless the joint left image of the 36 operators on active S_D is all 256 states. Thus the unrestricted three-form parent map is locally surjective over the split generic-null DVR by nilpotent-radical lifting and Nakayama.",
        "boundary": "This excludes only the unrestricted/preimage three-form parent as a changed scalar image. A proper constrained 165-valued source, gauge subquotient, 429/4290 hook parent or derivative-mixing parent is not tested.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": ranks,
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
