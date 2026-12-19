#!/usr/bin/env python3
"""Independent B4 character and Chevalley checks for theta7 target bases."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta7_target_highest_bind.json"
OUT = BASE / "theta7_target_highest_independent_audit.json"
TARGETS = {"16": (1, 1, 1, 1), "128": (3, 1, 1, 1)}
RHO = (7, 5, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_character(degree: int) -> Counter:
    result = Counter()
    for word in itertools.combinations(range(16), degree):
        result[tuple(sum(spin.sw(s)[i] for s in word) for i in range(4))] += 1
    return result


def sign_sort(word: tuple[int, ...]) -> int:
    if len(set(word)) != len(word):
        return 0
    swaps = sum(word[i] > word[j] for i in range(len(word)) for j in range(i+1, len(word)))
    return -1 if swaps & 1 else 1


def multiplicity(left: Counter, right: Counter, highest: tuple[int, ...]) -> int:
    shifted = [x+y for x, y in zip(highest, RHO)]
    result = 0
    for permutation in itertools.permutations(range(4)):
        parity = sign_sort(permutation)
        for signs in itertools.product((-1, 1), repeat=4):
            weight = tuple(signs[i] * shifted[permutation[i]] - RHO[i] for i in range(4))
            count = sum(n * right.get(tuple(weight[i]-w[i] for i in range(4)), 0)
                        for w, n in left.items())
            result += parity * signs[0]*signs[1]*signs[2]*signs[3] * count
    return result


def raising_zero(seed: list) -> bool:
    images = [defaultdict(int) for _ in range(4)]
    for radical, active, value in seed:
        r, a = tuple(radical), tuple(active)
        for root in range(4):
            for factor, word in enumerate((r, a)):
                for slot, old in enumerate(word):
                    new = spin.spin_raise(old, root)
                    if new is None:
                        continue
                    moved = word[:slot] + (new,) + word[slot+1:]
                    sign = sign_sort(moved)
                    if not sign:
                        continue
                    output = (tuple(sorted(moved)), a) if factor == 0 else (r, tuple(sorted(moved)))
                    images[root][output] += value * sign
    return all(all(v == 0 for v in image.values()) for image in images)


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and len(primary["blocks"]) == 8
    chars = [wedge_character(j) for j in range(8)]
    report_blocks = []
    for j in range(8):
        block = primary["blocks"][j]
        assert block["radical_degree"] == j
        result = {label: multiplicity(chars[j], chars[7-j], target)
                  for label, target in TARGETS.items()}
        assert all(result[label] == block[label]["multiplicity"] for label in TARGETS)
        assert block["W320_singlet_count"] == 4*result["16"] + 2*result["128"]
        seed_count = 0
        for label in TARGETS:
            path = BASE / f"theta7_target_highest_j{j}_{label}.json"
            data = json.loads(path.read_text())
            assert data["passed"] and len(data["basis"]) == result[label]
            assert data["weight_columns"] - data["rank"] == result[label]
            assert all(raising_zero(seed) for seed in data["basis"])
            seed_count += result[label]
        report_blocks.append({"radical_degree": j, "characters": result,
                              "w320_singlets": block["W320_singlet_count"],
                              "all_highest_seeds_four_raise_zero": seed_count})
        print(j, result, seed_count, flush=True)
    assert sum(x["w320_singlets"] for x in report_blocks) == 260
    report = {
        "schema": "direct-splitting-fourform330-theta7-highest-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "blocks": report_blocks,
        "total_spin9_scalar_target_channels": 260,
        "scope": "Independent B4 Weyl-alternant multiplicities and four exact raising residuals on every abstract type16/type128 theta7 highest seed. Physical W320 embedding, dual pairing and full projected-D target are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
