#!/usr/bin/env python3
"""Exact cached W8 radical exterior action and direct 8! controls."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'docs/11d-offshell-work/P06/actual-image-selector-n8-radial-wedge-control.json'


@lru_cache(maxsize=500000)
def wedge(word: tuple[int, ...], state: int) -> tuple[tuple[int, int], ...]:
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


def direct(word: tuple[int, ...], state: int) -> dict[int, int]:
    out = defaultdict(int)
    for permutation in itertools.permutations(word):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(8) for j in range(i + 1, 8)) & 1
        coefficient = -1 if parity else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            coefficient *= step
            if not coefficient:
                break
        if coefficient:
            out[target] += coefficient
    assert all(value % 40320 == 0 for value in out.values())
    return {target: value // 40320 for target, value in out.items() if value}


def main() -> None:
    words = ((0, 1, 2, 3, 4, 5, 6, 7),
             (0, 1, 2, 3, 12, 13, 14, 15),
             (0, 2, 4, 6, 9, 11, 13, 15),
             (1, 3, 5, 7, 8, 10, 12, 14))
    states = (0, 1, 15, 31, 63, 127, 128, 255)
    controls = []
    nonzero = 0
    for word in words:
        for state in states:
            observed = dict(wedge(word, state))
            direct_value = direct(word, state)
            assert observed == direct_value
            nonzero += bool(observed)
            controls.append({'word': list(word), 'radial_state': state,
                             'action': [list(x) for x in sorted(observed.items())]})
    assert nonzero
    report = {'schema': 'p06-selector-n8-radial-wedge-control-v1', 'passed': True,
              'direct_8factorial_checks': len(controls),
              'nonzero_controls': nonzero,
              'metric_paired_words': sum(any(a + b == 15 for a, b in itertools.combinations(word, 2))
                                         for word in words),
              'controls': controls,
              'scope': 'Cached exact recurrence W_n=(1/n) sum_j (-1)^j r_j W_(n-1) compared with direct 40320-permutation antisymmetrization on 32 deterministic word/state pairs. Not an all-state N8 or selector certificate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(), nonzero)


if __name__ == '__main__':
    main()
