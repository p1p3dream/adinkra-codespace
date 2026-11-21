#!/usr/bin/env python3
"""Prove the six-row functional's Spin10 orbit spans the W1408 non-old dual."""

import hashlib
import itertools
import json
from collections import defaultdict, deque
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_nonold_source_screen_v1 import quotient_return
from direct_p04_w1408_old_intersection_exact_v1 import (
    gamma_traceless_spatial, wedge_gamma,
)
from p04_aux330_variance_canary import spin_action, vector_action
from p04_new_fermion1408_hook429_probe_v2 import G, projector
from p04_new_fermion1408_return_variance_v2 import act_w

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
DUAL = BASE / "w1408_nonold_return_six_row_v1.json"
INTERSECTION = BASE / "w1408_old_intersection_exact_v1.json"
OUT = BASE / "w1408_nonold_functional_orbit_v1.json"
PAIRS = list(itertools.combinations(range(11), 2))
KEYS = [(a, b, spin) for a, b in PAIRS for spin in range(32)]
INDEX = {key: index for index, key in enumerate(KEYS)}
GENERATORS = list(zip(range(1, 10), range(2, 11)))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def act_y(y, generator):
    out = [0] * 352
    for axis in range(1, 11):
        for spin, value in enumerate(y[32 * axis:32 * axis + 32]):
            if not value:
                continue
            for target, factor in vector_action(
                    *generator, axis, False):
                out[32 * target + spin] += value * factor
            target, factor = spin_action(G, *generator, spin)
            out[32 * axis + target] += value * factor
    return out


def insert_mod(basis, original, prime):
    row = {index: value % prime for index, value in original.items()
           if value % prime}
    while row:
        pivot = min(row)
        if pivot not in basis:
            inverse = pow(row[pivot], -1, prime)
            basis[pivot] = {i: value * inverse % prime
                            for i, value in row.items()}
            return pivot
        factor = row.pop(pivot)
        for index, value in basis[pivot].items():
            if index == pivot:
                continue
            updated = (row.get(index, 0) - factor * value) % prime
            if updated:
                row[index] = updated
            else:
                row.pop(index, None)
    return None


def apply_adjoint(vector, adjacency, prime=None):
    out = defaultdict(int)
    for output, value in vector.items():
        for source, factor in adjacency[output]:
            out[source] += value * factor
    if prime:
        return {index: value % prime for index, value in out.items()
                if value % prime}
    return {index: value for index, value in out.items() if value}


def orbit_rank(seed, adjacencies, prime):
    basis = {}
    queue = deque()
    assert insert_mod(basis, seed, prime) is not None
    queue.append({index: value % prime for index, value in seed.items()
                  if value % prime})
    processed = 0
    max_support = len(seed)
    while queue and len(basis) < 1120:
        vector = queue.popleft()
        processed += 1
        for adjacency in adjacencies:
            image = apply_adjoint(vector, adjacency, prime)
            if insert_mod(basis, image, prime) is not None:
                queue.append(image)
                max_support = max(max_support, len(image))
    return {
        "rank": len(basis),
        "processed_orbit_vectors": processed,
        "frontier_size_at_target_rank": len(queue),
        "max_unreduced_support": max_support,
        "pivot_columns": sorted(basis),
    }


def main():
    assert not OUT.exists()
    dual = json.loads(DUAL.read_text())
    intersection = json.loads(INTERSECTION.read_text())
    assert dual["passed"] and intersection["passed"]
    assert intersection["W1408_return_mod_old_BF_exact_dimension"] == 1120
    rows = dual["six_row_dual"]
    seed = {}
    for index, key in enumerate(KEYS):
        value = 180 * quotient_return(projector({key: 1}), rows)
        assert value.denominator == 1
        if value:
            seed[index] = int(value)
    assert len(seed) == 6
    old_overlap_annihilation = 0
    covariance_checks = 0
    for vector in range(1, 11):
        for spin in range(32):
            y = gamma_traceless_spatial(vector, spin)
            w = wedge_gamma(y)
            assert sum(value * w.get(KEYS[index], 0)
                       for index, value in seed.items()) == 0
            old_overlap_annihilation += 1
            for generator in GENERATORS:
                lhs = act_w(w, generator)
                rhs = wedge_gamma(act_y(y, generator))
                assert lhs == rhs, (vector, spin, generator)
                covariance_checks += 1
    adjacencies = []
    for generator in GENERATORS:
        adjacency = [[] for _ in KEYS]
        for column, key in enumerate(KEYS):
            for output, value in act_w({key: 1}, generator).items():
                adjacency[INDEX[output]].append((column, value))
        adjacencies.append(adjacency)
    # Verify the transpose convention on independent sparse examples.
    transpose_checks = 0
    for generator, adjacency in zip(GENERATORS, adjacencies):
        for key in (KEYS[0], KEYS[175], KEYS[711], KEYS[1759]):
            left = apply_adjoint(seed, adjacency).get(INDEX[key], 0)
            right = sum(seed.get(INDEX[output], 0) * value
                        for output, value in act_w({key: 1}, generator).items())
            assert left == right
            transpose_checks += 1
    ranks = {}
    for prime in (7, 11):
        result = orbit_rank(seed, adjacencies, prime)
        assert result["rank"] == 1120
        ranks[str(prime)] = result
        print("prime", prime, "rank", result["rank"],
              "processed", result["processed_orbit_vectors"], flush=True)
    # Exact annihilation and covariance give an upper bound 1120. Either
    # modular lower bound 1120 therefore proves the orbit rank exactly.
    report = {
        "schema": "direct-p04-w1408-nonold-functional-orbit-v1",
        "passed": True,
        "initial_ambient_dual_support": len(seed),
        "adjacent_spatial_generators": [list(item) for item in GENERATORS],
        "old_overlap_basis_annihilation_checks": old_overlap_annihilation,
        "old_overlap_covariance_checks": covariance_checks,
        "dual_action_transpose_checks": transpose_checks,
        "modular_orbit_ranks": ranks,
        "exact_orbit_rank": 1120,
        "proof": "The seed annihilates the exact 288-dimensional old overlap. All nine adjacent Spin10 generators preserve that overlap, so the orbit has dimension at most 1408-288=1120. Exact generator actions give modular orbit rank 1120 at two primes, proving equality.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DUAL, INTERSECTION, Path(__file__))},
        "scope": "Complete dual coverage of the W1408 constant-return quotient at p=e0. The orbit theorem upgrades a six-row test on every physical input to a test of the entire 1120-dimensional non-old quotient for W1408 constant-return compositions. It does not by itself classify separate derivative returns or solve gauge descent.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), covariance_checks, ranks["7"]["rank"])


if __name__ == "__main__":
    main()
