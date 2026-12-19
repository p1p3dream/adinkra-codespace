#!/usr/bin/env python3
"""Exact exterior highest bases for the full theta5 invariant W320 target."""

import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE / 'coupled_vector_320_theta5_target_character_v1.json'
OUT = BASE / 'coupled_vector_320_theta5_target_highest_v1.json'
TARGETS = {'16': (1, 1, 1, 1), '128': (3, 1, 1, 1)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(k, label, expected):
    target = TARGETS[label]
    active = defaultdict(list)
    for indices in itertools.combinations(range(16), 5-k):
        weight = tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns = []
    for radical in itertools.combinations(range(16), k):
        weight = tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        need = tuple(target[a]-weight[a] for a in range(4))
        columns.extend((radical, indices) for indices in active.get(need, ()))
    rows = defaultdict(dict)
    for j, (radical, active_indices) in enumerate(columns):
        for root in range(4):
            for factor, items in enumerate((radical, active_indices)):
                for slot, old in enumerate(items):
                    moved = spin.spin_raise(old, root)
                    if moved is None:
                        continue
                    changed = items[:slot] + (moved,) + items[slot+1:]
                    orientation = sign(changed)
                    if not orientation:
                        continue
                    key = ((root, tuple(sorted(changed)), active_indices)
                           if factor == 0 else
                           (root, radical, tuple(sorted(changed))))
                    add(rows, key, j, orientation)
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected, (k, label, len(basis), expected)
    for vector in basis:
        assert all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values())
    return {'weight_columns': len(columns), 'raising_rows': len(rows),
            'rank': rank, 'multiplicity': len(basis),
            'basis': [[[list(radical), list(active_indices), value]
                       for (radical, active_indices), value in zip(columns, vector)
                       if value] for vector in basis]}


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['passed'] and character['invariant_target_dimension'] == 88
    modules = {}
    for k in range(3):
        modules[str(k)] = {}
        for label in TARGETS:
            expected = character['theta5_by_radical_degree'][k][
                'spinor16' if label == '16' else 'vector_spinor128']
            modules[str(k)][label] = solve(k, label, expected)
            print('solved', k, label, expected, flush=True)
    for k in range(3, 6):
        modules[str(k)] = {}
        for label, item in modules[str(5-k)].items():
            basis = [[[active, radical, value]
                      for radical, active, value in seed] for seed in item['basis']]
            expected = character['theta5_by_radical_degree'][k][
                'spinor16' if label == '16' else 'vector_spinor128']
            assert len(basis) == expected
            modules[str(k)][label] = {
                'multiplicity': len(basis), 'basis': basis,
                'factor_swap_from_radical_degree': 5-k,
            }
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta5-target-highest-v1',
        'passed': True,
        'modules': modules,
        'target_invariant_dimension': 88,
        'factor_swap_proof': ('Exchange the two identical Spin9 spinor '
                              'factors; their sum raising action is '
                              'conjugated by the exchange.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (CHAR, Path(__file__))},
        'boundary': ('Complete abstract exterior highest basis only. '
                     'Physical W320 pairing, source image and cokernel '
                     'coordinate remain separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
