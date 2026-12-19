#!/usr/bin/env python3
"""Independent signed-edge audit of abstract theta8 k2/k6 factor swap."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta8_k2_k6_swap_independent_audit.json"
TARGETS = {"36": (2, 2, 0, 0), "84": (2, 2, 2, 0), "126": (2, 2, 2, 2)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign_sort(word: tuple[int, ...]) -> int:
    if len(set(word)) != len(word):
        return 0
    sign = 1
    for i in range(len(word)):
        for j in range(i + 1, len(word)):
            if word[i] > word[j]:
                sign = -sign
    return sign


def weights(word: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(spin.sw(s)[i] for s in word) for i in range(4))


def columns(k: int, target: tuple[int, ...]):
    exterior = {j: list(itertools.combinations(range(16), j)) for j in (k, 8-k)}
    by_weight = defaultdict(list)
    for active in exterior[8-k]:
        by_weight[weights(active)].append(active)
    out = []
    for radical in exterior[k]:
        need = tuple(x-y for x, y in zip(target, weights(radical)))
        out.extend((radical, active) for active in by_weight.get(need, ()))
    return out


def edges(source):
    """Map (source column, root) to signed destination weight words."""
    ans = defaultdict(list)
    for col, (radical, active) in enumerate(source):
        for root in range(4):
            for side, word in enumerate((radical, active)):
                for slot, old in enumerate(word):
                    new = spin.spin_raise(old, root)
                    if new is None:
                        continue
                    moved = word[:slot] + (new,) + word[slot+1:]
                    phase = sign_sort(moved)
                    if not phase:
                        continue
                    output = (tuple(sorted(moved)), active) if side == 0 else (radical, tuple(sorted(moved)))
                    ans[(col, root)].append((output, phase))
    return ans


def residual(seed, source, edge):
    index = {word: i for i, word in enumerate(source)}
    out = defaultdict(int)
    for r, a, value in seed:
        col = index[(tuple(r), tuple(a))]
        for root in range(4):
            for word, phase in edge.get((col, root), ()):
                out[(root, word)] += value * phase
    return all(value == 0 for value in out.values())


def main():
    primary = BASE / "theta8_k2_k6_swap.json"
    summary = json.loads(primary.read_text())
    assert summary["passed"]
    checked = {}
    for label, target in TARGETS.items():
        old = BASE / f"theta8_highest_k2_{label}.json"
        new = BASE / f"theta8_highest_k6_{label}.json"
        d2, d6 = json.loads(old.read_text()), json.loads(new.read_text())
        c2, c6 = columns(2, target), columns(6, target)
        assert len(c2) == len(c6) == d2["weight_columns"] == d6["weight_columns"]
        assert len(d2["basis"]) == len(d6["basis"]) == summary["types"][label]["multiplicity"]
        e2, e6 = edges(c2), edges(c6)
        map6 = {word: i for i, word in enumerate(c6)}
        assert len(map6) == len(c6)
        for i, (r, a) in enumerate(c2):
            j = map6[(a, r)]
            for root in range(4):
                swapped = sorted((((out[1], out[0]), phase) for out, phase in e2.get((i, root), ())))
                direct = sorted(e6.get((j, root), ()))
                assert swapped == direct
        for old_seed, new_seed in zip(d2["basis"], d6["basis"]):
            assert [[a, r, value] for r, a, value in old_seed] == new_seed
            assert residual(new_seed, c6, e6)
        checked[label] = {
            "weight_columns": len(c6),
            "multiplicity": len(d6["basis"]),
            "signed_edges_checked": sum(len(x) for x in e6.values()),
            "all_four_raising_residuals_zero": True,
            "source_sha256": sha(old),
            "target_sha256": sha(new),
        }
    report = {
        "schema": "direct-splitting-fourform330-theta8-k2-k6-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(primary),
        "types": checked,
        "scope": "Exact abstract signed k2/k6 factor swap and all four raising checks for 24 highest seeds. Physical transport and projected derivative are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
