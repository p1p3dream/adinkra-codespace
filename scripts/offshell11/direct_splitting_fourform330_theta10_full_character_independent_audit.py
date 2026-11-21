#!/usr/bin/env python3
"""Independent B4 Weyl-character census of every theta10 source/target block."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRE = BASE / 'theta10_lift_preflight.json'
OUT = BASE / 'theta10_full_character_independent_audit.json'
RHO = (7, 5, 3, 1)
SOURCES = {'36': (2, 2, 0, 0), '84': (2, 2, 2, 0),
           '126': (2, 2, 2, 2)}
TARGETS = {'16': (1, 1, 1, 1), '128': (3, 1, 1, 1)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parity(permutation):
    return -1 if sum(permutation[i] > permutation[j]
                     for i in range(4) for j in range(i + 1, 4)) & 1 else 1


def convolution(left, right):
    result = Counter()
    for a, av in left.items():
        for b, bv in right.items():
            result[tuple(a[i] + b[i] for i in range(4))] += av * bv
    return result


def multiplicity(character, highest):
    shifted = tuple(highest[i] + RHO[i] for i in range(4))
    answer = 0
    for permutation in itertools.permutations(range(4)):
        sign = parity(permutation)
        for flips in itertools.product((-1, 1), repeat=4):
            query = tuple(flips[i] * shifted[permutation[i]] - RHO[i]
                          for i in range(4))
            answer += sign * flips[0] * flips[1] * flips[2] * flips[3] * character[query]
    assert answer >= 0
    return answer


def main():
    primary = json.loads(PRE.read_text())
    weights = [tuple(spin.sw(i)) for i in range(16)]
    exterior = []
    for k in range(11):
        exterior.append(Counter(tuple(sum(weights[i][axis] for i in word)
                                      for axis in range(4))
                                for word in itertools.combinations(range(16), k)))
    source = {}
    target = {}
    for k in range(6):
        char = convolution(exterior[k], exterior[10-k])
        row = {label: multiplicity(char, highest) for label, highest in SOURCES.items()}
        row['physical_total'] = row['36'] + 2 * row['84'] + row['126']
        for index in (k, 10-k):
            assert row == primary['theta10_source_by_radical_degree'][index]
            source[str(index)] = row
    for j in range(5):
        char = convolution(exterior[j], exterior[9-j])
        row = {label: multiplicity(char, highest) for label, highest in TARGETS.items()}
        row['W320_singlets'] = 4 * row['16'] + 2 * row['128']
        for index in (j, 9-j):
            assert row == primary['theta9_target_by_radical_degree'][index]
            target[str(index)] = row
    assert sum(row['physical_total'] for row in source.values()) == 650
    assert sum(row['W320_singlets'] for row in target.values()) == 660
    report = {'schema': 'direct-splitting-fourform330-theta10-full-character-independent-audit-v1',
              'passed': True, 'Weyl_group_order': 384,
              'theta10_source_by_radical_degree': source,
              'theta9_target_by_radical_degree': target,
              'physical_source_total': 650, 'physical_target_total': 660,
              'scope': 'Independent exact B4 character census. It proves multiplicities/physical branch counts, not source transport, projected-symbol rank or momentum lift.',
              'primary_sha256': sha(PRE)}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
