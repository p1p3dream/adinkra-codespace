#!/usr/bin/env python3
"""Direct 9! antisymmetry canaries for the cached N9 radical action."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as split
from p06_selector_n6_radial_wedge_independent_audit import wedge

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'docs/11d-offshell-work/P06/actual-image-selector-n9-radial-wedge-audit.json'
CASES = (
    (tuple(range(9)), 127),
    ((0, 1, 2, 3, 4, 5, 6, 14, 15), 127),
    ((0, 1, 2, 3, 4, 11, 12, 13, 14), 1),
    ((0, 2, 4, 6, 8, 10, 12, 14, 15), 85),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def direct(word: tuple[int, ...], state: int) -> dict[int, int]:
    assert len(word) == 9
    out = defaultdict(int)
    for permutation in itertools.permutations(word):
        parity = sum(permutation[i] > permutation[j]
                     for i in range(9) for j in range(i+1, 9)) & 1
        coefficient = -1 if parity else 1
        target = state
        for generator in reversed(permutation):
            step, target = split.prime_act(generator, target)
            coefficient *= step
            if not coefficient:
                break
        if coefficient:
            out[target] += coefficient
    divisor = math.factorial(9)
    assert all(value % divisor == 0 for value in out.values())
    return {target: value//divisor for target, value in out.items() if value}


def main() -> None:
    entries = []
    for word, state in CASES:
        exact = direct(word, state)
        recursive = dict(wedge(word, state))
        assert exact == recursive and exact
        entries.append({'word': list(word), 'input_radial_state': state,
                        'nonzero_outputs': [[key, value] for key, value in sorted(exact.items())],
                        'has_metric_pair': any(a+b == 15 for a, b in itertools.combinations(word, 2))})
        print(word, state, exact, flush=True)
    receipt = {'schema': 'p06-selector-n9-radial-wedge-audit-v1', 'passed': True,
               'direct_9_factorial_canaries': len(entries), 'entries': entries,
               'recurrence_identity': 'W_n=(1/n) sum_j (-1)^j r_j W_(n-1)(omit j), the exact exterior antisymmetrizer identity',
               'input_sha256': {str(Path(split.__file__).relative_to(ROOT)): sha(Path(split.__file__))},
               'scope': 'Direct nonzero N9 radical-word controls only. Complete N9 source weight rows and selector remain open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
