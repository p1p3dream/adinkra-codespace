#!/usr/bin/env python3
"""Exact Spin(9) highest bases for the first coupled-vector 320 lift."""

import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel

OUT = (ROOT / 'results/direct_splitting_fourform330_d1_20261031/'
       'coupled_vector_320_theta2_theta4_highest_v1.json')
TARGETS = {'scalar': (0, 0, 0, 0), 'vector9': (2, 0, 0, 0)}
EXPECTED = {
    2: {1: {'scalar': 1, 'vector9': 1}},
    4: {1: {'scalar': 0, 'vector9': 1},
        2: {'scalar': 2, 'vector9': 2},
        3: {'scalar': 0, 'vector9': 1}},
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(items):
    if len(set(items)) != len(items):
        return 0
    inversions = sum(items[i] > items[j]
                     for i in range(len(items)) for j in range(i + 1, len(items)))
    return -1 if inversions & 1 else 1


def solve(degree, radical_degree, label, target):
    columns = [(radical, active)
               for radical in itertools.combinations(range(16), radical_degree)
               for active in itertools.combinations(range(16), degree-radical_degree)
               if tuple(sum(spin.sw(i)[a] for i in radical + active)
                        for a in range(4)) == target]
    rows = defaultdict(dict)
    for column, (radical, active) in enumerate(columns):
        for root in range(4):
            for factor, items in enumerate((radical, active)):
                for slot, old in enumerate(items):
                    moved = spin.spin_raise(old, root)
                    if moved is None:
                        continue
                    changed = items[:slot] + (moved,) + items[slot+1:]
                    orientation = sign(changed)
                    if orientation:
                        key = ((root, tuple(sorted(changed)), active)
                               if factor == 0 else
                               (root, radical, tuple(sorted(changed))))
                        add(rows, key, column, orientation)
    rank, basis = exact_kernel(rows, len(columns))
    expected = EXPECTED.get(degree, {}).get(radical_degree, {}).get(label, 0)
    assert len(basis) == expected, (degree, radical_degree, label,
                                    len(basis), expected)
    for vector in basis:
        assert all(sum(value * vector[index] for index, value in row.items()) == 0
                   for row in rows.values())
    return {'weight_columns': len(columns), 'raising_rows': len(rows),
            'rank': rank, 'multiplicity': len(basis),
            'basis': [[[list(radical), list(active), coefficient]
                       for (radical, active), coefficient in zip(columns, vector)
                       if coefficient] for vector in basis]}


def main():
    assert not OUT.exists()
    modules = {str(degree): {
        str(k): {label: solve(degree, k, label, target)
                 for label, target in TARGETS.items()}
        for k in range(degree+1)}
        for degree in (2, 4)}
    totals = {str(degree): sum(
        (2 if label == 'scalar' else 1) * item['multiplicity']
        for k in modules[str(degree)].values() for label, item in k.items())
        for degree in (2, 4)}
    assert totals == {'2': 3, '4': 8}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-lowtype-highest-v1',
        'passed': True,
        'equation': 'T330(U4) + lambda P320 D Ua = 0',
        'parent_vector_decomposition': '1 + 9 + 1 at fixed nonzero null momentum',
        'modules': modules,
        'physical_invariant_source_channels': totals,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(spin.__file__), Path(__file__))},
        'boundary': ('Exact highest vectors only. The vector derivative images, '
                     'first-lift rank, scalar retention, physical quotient and '
                     'off-shell closure are not asserted.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'physical_channels': totals,
                      'highest_supports': {
                          degree: {label: [len(seed)
                                  for block in modules[degree].values()
                                  for seed in block[label]['basis']]
                                  for label in TARGETS}
                          for degree in modules}}, sort_keys=True))


if __name__ == '__main__':
    main()
