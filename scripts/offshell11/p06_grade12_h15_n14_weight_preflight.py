#!/usr/bin/env python3
"""Complete raw type-768 target-weight dimensions for the h14 N14 ambient correction."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade12-h15-n14-weight-preflight.json'
TARGET = (3, 3, 3, 1)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def weight(kind, shape):
    result = (0, 0, 0, 0)
    for axis in (shape[:1] if kind == '128' else shape):
        result = add(result, spin.vw(axis))
    if kind == '128':
        result = add(result, spin.sw(shape[1]))
    return result


def main() -> None:
    radial = Counter()
    for word in itertools.combinations(range(16), 14):
        value = (0, 0, 0, 0)
        for index in word:
            value = add(value, spin.sw(index))
        radial[value] += 1
    shapes = {'44': list(itertools.combinations_with_replacement(range(9), 2)),
              '84': list(itertools.combinations(range(9), 3)),
              '128': list(itertools.product(range(9), range(16)))}
    sectors = []
    for left, right in (('44', '128'), ('84', '128'), ('128', '44'), ('128', '84')):
        left_weights = Counter(weight(left, shape) for shape in shapes[left])
        right_weights = Counter(weight(right, shape) for shape in shapes[right])
        count = sum(a * b * radial[tuple(TARGET[i] - u[i] - v[i] for i in range(4))]
                    for u, a in left_weights.items() for v, b in right_weights.items())
        sectors.append({'sector': left + 'x' + right, 'raw_weight_columns': count})
    assert [x['raw_weight_columns'] for x in sectors] == [836, 1733, 836, 1733]
    report = {'schema': 'p06-grade12-h15-n14-weight-preflight-v1', 'passed': True,
              'spin9_target_doubled_weight': list(TARGET),
              'radical_weight_count': len(radial),
              'sectors': sectors,
              'total_raw_target_weight_columns_per_selected_row': sum(x['raw_weight_columns'] for x in sectors),
              'height_fourteen_correction_inventory': 'N14+s*N12+s²*N10+s³*N8+s⁴*N6+s⁵*N4+s⁶*N2+s⁷*N0',
              'scope': 'Exact raw tensor weight count only, before any Fhat row, C_sigma, regular lattice or selector inference.'}
    assert report['total_raw_target_weight_columns_per_selected_row'] == 5138
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(), report['total_raw_target_weight_columns_per_selected_row'])


if __name__ == '__main__':
    main()
