#!/usr/bin/env python3
"""Exact exterior highest basis for one theta7 W320 target sector."""
import argparse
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

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta7_target_character_v1.json'
TARGETS = {'16': (1, 1, 1, 1), '128': (3, 1, 1, 1)}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def solve(k, label, expected):
    target = TARGETS[label]
    active = defaultdict(list)
    for indices in itertools.combinations(range(16), 7-k):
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
                    changed = items[:slot]+(moved,)+items[slot+1:]
                    orientation = sign(changed)
                    if not orientation:
                        continue
                    key = ((root, tuple(sorted(changed)), active_indices)
                           if factor == 0 else
                           (root, radical, tuple(sorted(changed))))
                    add(rows, key, j, orientation)
    print(json.dumps({'stage': 'eliminate', 'grade': k, 'label': label,
                      'columns': len(columns), 'rows': len(rows)}), flush=True)
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected, (k, label, len(basis), expected)
    for vector in basis:
        assert all(sum(value*vector[j] for j, value in row.items()) == 0
                   for row in rows.values())
    return {'weight_columns': len(columns), 'raising_rows': len(rows),
            'rank': rank, 'multiplicity': len(basis),
            'basis': [[[list(radical), list(active_indices), value]
                       for (radical, active_indices), value in zip(columns, vector)
                       if value] for vector in basis]}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('grade', type=int, choices=range(8))
    parser.add_argument('label', choices=('16', '128'))
    args = parser.parse_args()
    k, label = args.grade, args.label
    out = BASE/f'coupled_vector_320_theta7_target_highest_k{k}_{label}_v1.json'
    assert not out.exists()
    char = json.loads(CHAR.read_text())
    assert char['passed'] and char['invariant_target_dimension'] == 260
    expected = char['theta7_by_radical_degree'][k][
        'spinor16' if label == '16' else 'vector_spinor128']
    if k <= 3:
        result = solve(k, label, expected)
    else:
        lower_path = BASE/f'coupled_vector_320_theta7_target_highest_k{7-k}_{label}_v1.json'
        lower = json.loads(lower_path.read_text())
        assert lower['passed']
        basis = [[[active, radical, value]
                  for radical, active, value in seed]
                 for seed in lower['basis']]
        assert len(basis) == expected
        result = {'multiplicity': expected, 'basis': basis,
                  'factor_swap_from_radical_degree': 7-k}
    result.update({'schema': 'coupled-vector-320-theta7-target-highest-batch-v1',
                   'passed': True, 'theta_degree': 7, 'radical_degree': k,
                   'target_type': label,
                   'bindings': {str(p.relative_to(ROOT)): sha(p)
                                for p in (CHAR, Path(__file__))},
                   'boundary': 'Exact exterior highest basis only. Complete physical pivot frame and residual pairing remain separate.'})
    out.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'grade': k, 'label': label, 'copies': expected,
                      'supports': [len(x) for x in result['basis']]}), flush=True)

if __name__ == '__main__':
    main()
