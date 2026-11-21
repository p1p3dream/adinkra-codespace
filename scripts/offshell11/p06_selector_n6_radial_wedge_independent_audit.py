#!/usr/bin/env python3
"""Recursive W6 radial Clifford action with direct antisymmetry controls."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-selector-n6-radial-wedge-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=500000)
def wedge(word: tuple[int, ...], state: int) -> tuple[tuple[int, int], ...]:
    """Normalized exterior Clifford product, exact integer output."""
    if not word:
        return ((state, 1),)
    if len(word) == 1:
        coefficient, output = split.prime_act(word[0], state)
        return ((output, coefficient),) if coefficient else ()
    out = defaultdict(int)
    for j, generator in enumerate(word):
        rest = word[:j] + word[j + 1:]
        for middle, coefficient in wedge(rest, state):
            step, target = split.prime_act(generator, middle)
            if step:
                out[target] += (-1 if j & 1 else 1) * step * coefficient
    order = len(word)
    assert all(value % order == 0 for value in out.values())
    return tuple(sorted((target, value // order) for target, value in out.items() if value))


def direct_six(word: tuple[int, ...], state: int) -> dict[int, int]:
    out = defaultdict(int)
    for permutation in itertools.permutations(word):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(6) for j in range(i + 1, 6)) & 1
        coefficient = -1 if parity else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            coefficient *= step
            if not coefficient:
                break
        if coefficient:
            out[target] += coefficient
    assert all(value % 720 == 0 for value in out.values())
    return {target: value // 720 for target, value in out.items() if value}


def main() -> None:
    all_sextuples = list(itertools.combinations(range(16), 6))
    assert len(all_sextuples) == 8008
    chosen = [all_sextuples[i] for i in
              (0, 1, 15, 63, 127, 255, 511, 1023, 2047, 4095, 6000, 7000, 8007)]
    chosen += [(0, 1, 2, 13, 14, 15), (0, 2, 4, 11, 13, 15),
               (1, 3, 5, 10, 12, 14)]
    chosen = tuple(dict.fromkeys(tuple(sorted(x)) for x in chosen))
    checks = 0
    nonzero = 0
    metric_paired = 0
    first_nonzero = None
    for word in chosen:
        metric_paired += any(a + b == 15 for a, b in itertools.combinations(word, 2))
        for state in range(256):
            recursive = dict(wedge(word, state))
            direct = direct_six(word, state)
            assert recursive == direct, (word, state, recursive, direct)
            checks += 1
            nonzero += bool(direct)
            if direct and first_nonzero is None:
                first_nonzero = [list(word), state, sorted(direct.items())]
    assert checks == len(chosen) * 256 and nonzero and metric_paired
    receipt = {
        "schema": "p06-selector-n6-radial-wedge-independent-audit-v1",
        "passed": True,
        "all_sorted_sextuples": 8008,
        "sampled_sorted_sextuples": [list(x) for x in chosen],
        "sampled_sextuples_with_metric_pairs": metric_paired,
        "radial_states_per_sextuple": 256,
        "exact_recursive_vs_720_permutation_checks": checks,
        "nonzero_actions": nonzero,
        "first_nonzero_control": first_nonzero,
        "scope": "Cached exterior recurrence W_n=(1/n) sum_j (-1)^j r_j W_(n-1) gives exact W6 on every queried word/state. Direct 720-permutation/720 controls test all 256 states for 16 deterministic sextuples including complementary metric pairs. This validates normalization and contractions for a sparse N6 row evaluator, not the whole 8008×256 table or any selector claim.",
        "input_sha256": {str(Path(split.__file__).relative_to(ROOT)):
                         sha(Path(split.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks, nonzero, metric_paired)


if __name__ == "__main__":
    main()
