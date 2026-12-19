#!/usr/bin/env python3
"""Independent B4 character and sparse-raising audit of theta-ten source k3/126."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta10_source_highest_k3_126.json"
OUT = BASE / "theta10_source_highest_k3_126_independent_audit.json"
TARGET = (2, 2, 2, 2)
RHO = (7, 5, 3, 1)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign_perm(perm):
    return -1 if sum(perm[i] > perm[j] for i in range(4) for j in range(i+1, 4)) & 1 else 1


def character():
    weights = [tuple(spin.sw(i)) for i in range(16)]
    left = Counter(tuple(sum(weights[i][a] for i in word) for a in range(4))
                   for word in itertools.combinations(range(16), 3))
    right = Counter(tuple(sum(weights[i][a] for i in word) for a in range(4))
                    for word in itertools.combinations(range(16), 7))
    total = Counter()
    for x, u in left.items():
        for y, v in right.items():
            total[tuple(x[a]+y[a] for a in range(4))] += u*v
    shifted = tuple(TARGET[a]+RHO[a] for a in range(4))
    multiplicity = 0
    for perm in itertools.permutations(range(4)):
        parity = sign_perm(perm)
        for flips in itertools.product((-1, 1), repeat=4):
            query = tuple(flips[a]*shifted[perm[a]]-RHO[a] for a in range(4))
            multiplicity += parity*flips[0]*flips[1]*flips[2]*flips[3]*total[query]
    return multiplicity


def orientation(word):
    if len(word) != len(set(word)):
        return 0
    return -1 if sum(word[i] > word[j] for i in range(len(word))
                     for j in range(i+1, len(word))) & 1 else 1


def raises(radical, active):
    for root in range(4):
        for side, word in enumerate((radical, active)):
            for slot, old in enumerate(word):
                new = spin.spin_raise(old, root)
                if new is None:
                    continue
                moved = word[:slot]+(new,)+word[slot+1:]
                sign = orientation(moved)
                if sign:
                    key = (root, tuple(sorted(moved)), active) if side == 0 else (
                        root, radical, tuple(sorted(moved)))
                    yield key, sign


def modular_rank(vectors, prime):
    pivots = {}
    for vector in vectors:
        row = {key:value%prime for key, value in vector.items() if value%prime}
        while row:
            lead = min(row)
            if lead not in pivots:
                inverse = pow(row[lead], -1, prime)
                pivots[lead] = {key:value*inverse%prime for key, value in row.items()}
                break
            old = pivots[lead]
            factor = row[lead]
            row = {key:(row.get(key, 0)-factor*old.get(key, 0))%prime
                   for key in set(row)|set(old)}
            row = {key:value for key, value in row.items() if value}
    return len(pivots)


def main():
    data = json.loads(PRIMARY.read_text())
    assert data["passed"] and data["radical_degree"] == 3 and data["external_type"] == "126"
    assert character() == 23
    right_by_weight = defaultdict(list)
    for active in itertools.combinations(range(16), 7):
        weight = tuple(sum(spin.sw(i)[a] for i in active) for a in range(4))
        right_by_weight[weight].append(active)
    columns = []
    row_keys = set()
    for radical in itertools.combinations(range(16), 3):
        weight = tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        needed = tuple(TARGET[a]-weight[a] for a in range(4))
        for active in right_by_weight.get(needed, ()):
            columns.append((radical, active))
            row_keys.update(key for key, _ in raises(radical, active))
    assert len(columns) == data["weight_columns"] == 16993
    assert len(row_keys) == data["raising_rows"] == 37498
    independent = []
    supports = []
    total_raised_terms = 0
    for seed in data["basis"]:
        residual = defaultdict(int)
        vector = {}
        for radical, active, coefficient in seed:
            radical, active = tuple(radical), tuple(active)
            assert len(radical) == 3 and len(active) == 7
            assert tuple(sum(spin.sw(i)[a] for i in radical+active) for a in range(4)) == TARGET
            vector[radical, active] = vector.get((radical, active), 0)+coefficient
            for key, sign in raises(radical, active):
                residual[key] += coefficient*sign
                total_raised_terms += 1
        assert len(vector) == len(seed)
        assert all(value == 0 for value in residual.values())
        independent.append(vector)
        supports.append(len(seed))
    assert len(independent) == data["multiplicity"] == 23
    ranks = {str(prime):modular_rank(independent, prime) for prime in (65521, 65537)}
    assert ranks == {"65521": 23, "65537": 23}
    # Exact highest dimension is at most character multiplicity 23; modular
    # independence gives rational dimension at least 23.
    report = {
        "schema": "direct-splitting-fourform330-theta10-k3-126-highest-independent-audit-v1",
        "passed": True,
        "independent_weyl_alternant_multiplicity": 23,
        "independent_weight_columns": len(columns),
        "independent_raising_row_keys": len(row_keys),
        "all_23_sparse_seeds_exact_four_root_residual_zero": True,
        "modular_independence_ranks": ranks,
        "exact_nullity_by_character_upper_and_modular_lower": 23,
        "seed_supports": supports,
        "raised_terms_checked": total_raised_terms,
        "primary_sha256": sha(PRIMARY),
        "scope": "Complete abstract theta-ten source highest basis at radical degree3 external type126 in Lambda3(16) tensor Lambda7(16). Physical external coevaluation, transport and momentum lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
