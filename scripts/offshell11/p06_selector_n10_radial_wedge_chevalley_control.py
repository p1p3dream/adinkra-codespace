#!/usr/bin/env python3
"""N10 radial wedge: independent Chevalley contraction versus symmetric recurrence."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n8_radial_wedge_control import wedge as symmetric_wedge

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'docs/11d-offshell-work/P06/actual-image-selector-n10-radial-wedge-chevalley-control.json'


def gamma(index: int, state: int) -> dict[int, int]:
    coefficient, output = split.prime_act(index, state)
    return {output: coefficient} if coefficient else {}


def metric(i: int, j: int) -> int:
    out = defaultdict(int)
    for middle, coefficient in gamma(j, 0).items():
        for target, step in gamma(i, middle).items():
            out[target] += coefficient * step
    for middle, coefficient in gamma(i, 0).items():
        for target, step in gamma(j, middle).items():
            out[target] += coefficient * step
    assert {target for target, value in out.items() if value}.issubset({0})
    assert out.get(0, 0) % 2 == 0
    return out.get(0, 0) // 2


METRIC = {(i, j): metric(i, j) for i in range(16) for j in range(i + 1, 16)}


@lru_cache(maxsize=500000)
def chevallley(word: tuple[int, ...], state: int) -> tuple[tuple[int, int], ...]:
    if not word:
        return ((state, 1),)
    first, rest = word[0], word[1:]
    out = defaultdict(int)
    for middle, coefficient in chevallley(rest, state):
        step, target = split.prime_act(first, middle)
        if step:
            out[target] += coefficient * step
    for k, other in enumerate(rest, start=1):
        pair = METRIC[(min(first, other), max(first, other))]
        if not pair:
            continue
        contracted = rest[:k - 1] + rest[k:]
        for target, coefficient in chevallley(contracted, state):
            out[target] += (-1 if k & 1 else 1) * pair * coefficient
    return tuple(sorted((target, value) for target, value in out.items() if value))


def main() -> None:
    for i, j in itertools.combinations(range(16), 2):
        g = METRIC[(i, j)]
        for state in range(256):
            anticommutator = defaultdict(int)
            for middle, coefficient in gamma(j, state).items():
                for target, step in gamma(i, middle).items():
                    anticommutator[target] += coefficient * step
            for middle, coefficient in gamma(i, state).items():
                for target, step in gamma(j, middle).items():
                    anticommutator[target] += coefficient * step
            assert {k: v for k, v in anticommutator.items() if v} == ({state: 2 * g} if g else {})
    all_words = list(itertools.combinations(range(16), 10))
    indices = (0, 1, 9, 31, 63, 127, 255, 511, 1023, 2047, 4095, 6000, 7000, 8007)
    words = [all_words[i] for i in indices]
    words.append((0, 1, 2, 3, 4, 5, 6, 8, 14, 15))
    words = list(dict.fromkeys(words))
    states = (0, 1, 15, 31, 63, 127, 128, 255)
    nonzero = 0
    for word in words:
        for state in states:
            direct = dict(chevallley(word, state))
            symmetric = dict(symmetric_wedge(word, state))
            assert direct == symmetric, (word, state, direct, symmetric)
            nonzero += bool(direct)
    assert nonzero and any(METRIC.values())
    report = {'schema': 'p06-selector-n10-radial-wedge-chevalley-control-v1',
              'passed': True,
              'all_clifford_anticommutators_checked': 120 * 256,
              'nonzero_metric_pairs': sum(bool(v) for v in METRIC.values()),
              'sampled_sorted_decatuples': [list(word) for word in words],
              'radial_states_per_decatuple': len(states),
              'exact_chevalley_vs_symmetric_checks': len(words) * len(states),
              'nonzero_controls': nonzero,
              'scope': 'Independent Chevalley one-generator contraction recurrence agrees with the symmetric 1/n antisymmetrization recurrence on deterministic N10 word/state canaries, after all 30,720 Clifford anticommutators. Full N10 row scan is separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(), nonzero)


if __name__ == '__main__':
    main()
