#!/usr/bin/env python3
"""Direct seven-generator antisymmetry controls for cached W7 action."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-selector-n7-radial-wedge-audit.json"
WORDS = ((0, 1, 2, 3, 4, 5, 6),
         (0, 1, 2, 3, 4, 14, 15),
         (0, 2, 4, 6, 9, 11, 15),
         (1, 3, 5, 7, 8, 10, 14))
STATES = (0, 1, 2, 3, 7, 15, 31, 63, 85, 127, 128, 170, 192, 240, 254, 255)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct(word, state):
    out = defaultdict(int)
    for permutation in itertools.permutations(word):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(7) for j in range(i + 1, 7)) & 1
        coefficient = -1 if parity else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            coefficient *= step
            if not coefficient:
                break
        if coefficient:
            out[target] += coefficient
    assert all(value % 5040 == 0 for value in out.values())
    return {target: value // 5040 for target, value in out.items() if value}


def main():
    checks = 0
    nonzero = 0
    metric_paired = 0
    first = None
    for word in WORDS:
        metric_paired += any(a + b == 15 for a, b in itertools.combinations(word, 2))
        for state in STATES:
            exact = direct(word, state)
            cached = dict(wedge(word, state))
            assert exact == cached
            checks += 1
            nonzero += bool(exact)
            if exact and first is None:
                first = [list(word), state, sorted(exact.items())]
    assert checks == 64 and nonzero and metric_paired
    receipt = {"schema": "p06-selector-n7-radial-wedge-audit-v1", "passed": True,
               "sampled_sorted_words": [list(x) for x in WORDS], "sampled_radial_states": list(STATES),
               "exact_recursive_vs_5040_permutation_checks": checks,
               "nonzero_actions": nonzero, "metric_paired_words": metric_paired,
               "first_nonzero_control": first,
               "input_sha256": {str(Path(split.__file__).relative_to(ROOT)): sha(Path(split.__file__))},
               "scope": "Exact direct 7! antisymmetry controls for cached W7 on four deterministic words and 16 states, including complementary metric pairs. It validates sampled normalization, not a full N7 correction scan or selector claim."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks, nonzero)


if __name__ == "__main__":
    main()
