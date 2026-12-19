#!/usr/bin/env python3
"""Independent B4 raw tensor weight count for the grade12 h9 N8 correction."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRIMARY = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-weight-preflight.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-weight-independent-audit.json'


def add(*weights: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(weight[i] for weight in weights) for i in range(4))


def neg(weight: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(-x for x in weight)


def count_product(a: Counter, b: Counter, c: Counter, target: tuple[int, ...]) -> int:
    # This is an independent convolution, not a per-source-column loop.
    ab = Counter()
    for wa, ma in a.items():
        for wb, mb in b.items():
            ab[add(wa, wb)] += ma * mb
    return sum(mult * c[add(target, neg(weight))] for weight, mult in ab.items())


def main() -> None:
    vector = [tuple(2 * (1 if axis == j else 0) for j in range(4)) for axis in range(4)]
    vector += [(0, 0, 0, 0)]
    vector += [neg(v) for v in reversed(vector[:4])]
    spinor = [tuple(signs) for signs in itertools.product((1, -1), repeat=4)]
    w44 = Counter(add(vector[i], vector[j]) for i, j in itertools.combinations_with_replacement(range(9), 2))
    w84 = Counter(add(*(vector[i] for i in ids)) for ids in itertools.combinations(range(9), 3))
    w128 = Counter(add(v, s) for v in vector for s in spinor)
    w8 = Counter(add(*(spinor[i] for i in ids)) for ids in itertools.combinations(range(16), 8))
    target = (3, 3, 3, 1)
    values = [count_product(w44, w128, w8, target), count_product(w84, w128, w8, target),
              count_product(w128, w44, w8, target), count_product(w128, w84, w8, target)]
    primary = json.loads(PRIMARY.read_text())
    assert values == [entry['raw_weight_columns'] for entry in primary['sectors']]
    assert values == [91345, 174762, 91345, 174762]
    assert len(w8) == 769 and sum(values) == 532214
    report = {
        'schema': 'p06-grade12-h9-n8-weight-independent-audit-v1',
        'passed': True,
        'primary_sha256': hashlib.sha256(PRIMARY.read_bytes()).hexdigest(),
        'vector_weights': vector,
        'spinor_weight_count': len(spinor),
        'radical_lambda8_weight_count': len(w8),
        'raw_sector_counts': values,
        'total_raw_columns': sum(values),
        'scope': 'Independent B4 weight convolution for complete raw N8 type768 source space, before physical trace, C_sigma, Fhat or selector rows.',
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == '__main__':
    main()
