#!/usr/bin/env python3
"""Independent j4/j5 exterior factor-swap raising audit."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta9_target_j4_j5_swap.json"
OUT = BASE / "theta9_target_j4_j5_swap_independent_audit.json"
TARGETS = {"16": (1, 1, 1, 1), "128": (3, 1, 1, 1)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(word):
    if len(set(word)) != len(word):
        return 0
    return -1 if sum(word[i] > word[j] for i in range(len(word))
                     for j in range(i+1, len(word))) & 1 else 1


def edges(radical, active):
    result = []
    for root in range(4):
        for side, word in enumerate((radical, active)):
            for slot, old in enumerate(word):
                new = spin.spin_raise(old, root)
                if new is None:
                    continue
                changed = word[:slot]+(new,)+word[slot+1:]
                sign = orientation(changed)
                if sign:
                    result.append((root, side, tuple(sorted(changed)), sign))
    return sorted(result)


def columns(degree, target):
    right = defaultdict(list)
    for word in itertools.combinations(range(16), 9-degree):
        weight = tuple(sum(spin.sw(i)[a] for i in word) for a in range(4))
        right[weight].append(word)
    for radical in itertools.combinations(range(16), degree):
        weight = tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        needed = tuple(target[a]-weight[a] for a in range(4))
        for active in right.get(needed, ()):
            yield radical, active


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    blocks = {}
    for label, target in TARGETS.items():
        left = list(columns(4, target))
        right = set(columns(5, target))
        assert len(left) == len(right) == primary["blocks"][label]["weight_columns"]
        checked = 0
        for radical, active in left:
            assert (active, radical) in right
            original = edges(radical, active)
            swapped = edges(active, radical)
            assert sorted((root, 1-side, word, sign)
                          for root, side, word, sign in original) == swapped
            checked += len(original)
        assert checked == primary["blocks"][label]["signed_raising_edges_checked"]
        blocks[label] = {"weight_columns": len(left), "signed_edges": checked,
                         "swapped_column_bijection": True, "all_signed_root_edges_match": True}
    assert (-1)**(4*5) == 1
    report = {
        "schema": "direct-splitting-fourform330-theta9-j4-j5-swap-independent-audit-v1",
        "passed": True,
        "blocks": blocks,
        "exterior_block_swap_sign": 1,
        "primary_sha256": sha(PRIMARY),
        "scope": "Exact abstract j4/j5 exterior column and signed raising-row permutation. Physical target pairing and theta-ten image remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
