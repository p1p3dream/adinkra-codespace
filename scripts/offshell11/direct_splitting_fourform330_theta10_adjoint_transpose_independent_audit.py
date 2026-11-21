#!/usr/bin/env python3
"""Exact exterior-root adjoint and nonconsecutive theta10 source canary."""

from __future__ import annotations

import hashlib
import itertools
import json
import random
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "theta10_source_highest_k3_126.json"
OUT = BASE / "theta10_adjoint_transpose_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exterior_action(word, root, transpose=False):
    out = {}
    for slot, old in enumerate(word):
        if transpose:
            moved = spin.spin_raise(old, root)
        else:
            moved = next((i for i in range(16) if spin.spin_raise(i, root) == old), None)
        if moved is None:
            continue
        changed = list(word)
        changed[slot] = moved
        if len(set(changed)) != len(changed):
            continue
        inversions = sum(changed[i] > changed[j] for i in range(len(changed))
                         for j in range(i + 1, len(changed)))
        key = tuple(sorted(changed))
        out[key] = out.get(key, 0) + (-1 if inversions & 1 else 1)
        if not out[key]:
            del out[key]
    return out


def tensor_action(key, root, transpose=False):
    radical, active = key
    out = defaultdict(int)
    for moved, coefficient in exterior_action(radical, root, transpose).items():
        out[moved, active] += coefficient
    for moved, coefficient in exterior_action(active, root, transpose).items():
        out[radical, moved] += coefficient
    return {k: v for k, v in out.items() if v}


def apply_path(source, path, transpose=False):
    current = dict(source)
    roots = reversed(path) if transpose else path
    for root in roots:
        following = defaultdict(int)
        for key, value in current.items():
            for target, coefficient in tensor_action(key, root, transpose).items():
                following[target] += value * coefficient
        current = {k: v for k, v in following.items() if v}
    return current


def main():
    checks = {}
    for degree in (3, 7):
        tuples = list(itertools.combinations(range(16), degree))
        edge_counts = []
        for root in range(4):
            lower_edges = {}
            upper_edges = {}
            for word in tuples:
                for target, coefficient in exterior_action(word, root).items():
                    lower_edges[target, word] = coefficient
                for target, coefficient in exterior_action(word, root, transpose=True).items():
                    upper_edges[word, target] = coefficient
            assert lower_edges == upper_edges
            edge_counts.append(len(lower_edges))
        checks[str(degree)] = {"dimension": len(tuples), "transpose_edge_counts": edge_counts}
    data = json.loads(HIGHEST.read_text())
    copy = 17
    seed = {(tuple(radical), tuple(active)): value
            for radical, active, value in data["basis"][copy]}
    assert len(seed) == 14265
    trials = []
    wrong_order_mutation = None
    random.seed(20261101)
    for path in ((3,), (3, 2), (3, 3), (3, 2, 3), (3, 3, 2)):
        lowered = apply_path(seed, path)
        if not lowered:
            continue
        targets = list(lowered)[:100] + random.sample(list(lowered), min(100, len(lowered)))
        zero_candidates = [
            (tuple(sorted(random.sample(range(16), 3))),
             tuple(sorted(random.sample(range(16), 7)))) for _ in range(100)
        ]
        targets += zero_candidates
        for target in targets:
            adjoint = apply_path({target: 1}, path, transpose=True)
            pairing = sum(seed.get(key, 0) * value for key, value in adjoint.items())
            assert pairing == lowered.get(target, 0)
            if len(path) > 1 and wrong_order_mutation is None:
                wrong = apply_path({target: 1}, tuple(reversed(path)), transpose=True)
                wrong_pairing = sum(seed.get(key, 0) * value for key, value in wrong.items())
                if wrong_pairing != pairing:
                    wrong_order_mutation = {
                        "path": list(path), "target": [list(x) for x in target],
                        "correct": pairing, "reversed_word": wrong_pairing,
                    }
        trials.append({"path": list(path), "direct_support": len(lowered),
                       "checked_target_words": len(targets),
                       "first_direct_target": [list(x) for x in next(iter(lowered))],
                       "first_direct_coefficient": next(iter(lowered.values()))})
    assert any(len(x["path"]) > 1 for x in trials)
    assert wrong_order_mutation is not None
    report = {
        "schema": "direct-splitting-fourform330-theta10-adjoint-transpose-independent-v1",
        "passed": True,
        "highest_sha256": sha(HIGHEST),
        "exterior_factor_exhaustive_transpose": checks,
        "tensor_product_transpose_reason": "L=L_rad tensor I + I tensor L_act, so transpose is the sum of the factor transposes; path order reverses.",
        "copy17_seed_support": len(seed),
        "copy17_direct_vs_adjoint_trials": trials,
        "wrong_word_order_mutation": wrong_order_mutation,
        "scope": "Exact abstract exterior adjoint identity and bounded nonconsecutive copy17 source control. Physical Hodge pairing, charge-dual transport, and complete 56-row direct physical copy17 remain separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
