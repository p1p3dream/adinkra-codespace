#!/usr/bin/env python3
"""Independent character and radical-degree check for 68 omitted θ8 channels."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIMARY = BASE / 'theta8_omitted_support.json'
FIRST = BASE / 'theta8_exact_separator.json'
SECOND = BASE / 'theta8_two_scalar_separators.json'
OUT = BASE / 'theta8_omitted_support_independent_audit.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    primary, first, second = [json.loads(path.read_text())
                              for path in (PRIMARY, FIRST, SECOND)]
    assert all(x['passed'] for x in (primary, first, second))
    spinor = list(itertools.product((1, -1), repeat=4))
    levels = [Counter({(0, 0, 0, 0): 1})] + [Counter() for _ in range(8)]
    for weight in spinor:
        for degree in range(8, 0, -1):
            for old, multiplicity in levels[degree-1].items():
                levels[degree][tuple(old[i] + weight[i] for i in range(4))] += multiplicity
    rho = (7, 5, 3, 1)
    weyl = []
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i+1, 4))
        for signs in itertools.product((1, -1), repeat=4):
            shifted = tuple(signs[i] * rho[permutation[i]] for i in range(4))
            weyl.append((shifted, (-1 if inversions & 1 else 1) * math.prod(signs)))
    highest = ((2, 2, 0, 0), (2, 2, 2, 0), (2, 2, 2, 2))
    source_counts = {}
    for degree in (0, 1, 6, 7, 8):
        character = Counter()
        for left, multiplicity_left in levels[degree].items():
            for right, multiplicity_right in levels[8-degree].items():
                character[tuple(left[i] + right[i] for i in range(4))] += \
                    multiplicity_left * multiplicity_right
        multiplicities = [sum(sign * character[tuple(weight[i] + rho[i] - shifted[i]
                                                   for i in range(4))]
                              for shifted, sign in weyl)
                          for weight in highest]
        total = multiplicities[0] + 2 * multiplicities[1] + multiplicities[2]
        source_counts[degree] = {'36_84_126_multiplicities': multiplicities,
                                 'physical_total': total}
    assert [source_counts[k]['physical_total'] for k in (0, 1, 6, 7, 8)] == [3, 15, 32, 15, 3]
    row_degree_counts = {}
    for name, separator in (('first', first), ('second', second['second_separator'])):
        degrees = Counter((row[2] & 65535).bit_count() for row in separator['rows'])
        assert set(degrees) == {2, 3, 4}
        row_degree_counts[name] = dict(sorted(degrees.items()))
    assert all({k, k-1}.isdisjoint({2, 3, 4}) for k in source_counts)
    report = {
        'schema': 'direct-splitting-fourform330-theta8-omitted-support-independent-audit-v1',
        'passed': True,
        'primary_sha256': sha(PRIMARY),
        'source_counts': source_counts,
        'omitted_total': sum(entry['physical_total'] for entry in source_counts.values()),
        'separator_target_radical_degrees': row_degree_counts,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, FIRST, SECOND)},
        'scope': 'Independent B4 Weyl character for 68 untransported degree-eight singlet source channels and exact radical-degree exclusion from both selected theta-seven separator row sets. Off-support projected-D image is not claimed zero.',
    }
    assert report['omitted_total'] == 68
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
