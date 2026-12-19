#!/usr/bin/env python3
"""Exact degree-three hook429 odd-factor highest bases."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
from certify_hook429_k1_spinor_highest_v1 import metric2, permutation_sign


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
GAMMA = OLD / 'coupled_vector_320_abstract_spin9_gamma_v1.json'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k3_odd_highest_v1.json'
WEIGHTS = ((3, 1, 1, 1), (3, 3, 1, 1))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(weight, expected, gamma):
    columns = [(h, b, c, v, a)
               for h in range(11)
               for b, c in itertools.combinations(range(11), 2)
               for v in range(9) for a in range(16)
               if all(source0.weight((h, b, c))[i] + spin.vw(v)[i] +
                      spin.sw(a)[i] == weight[i] for i in range(4))]
    rows = defaultdict(dict)
    for column, (h, b, c, v, a) in enumerate(columns):
        for root in range(4):
            for (moved,), value in source0.external_roots('vector', (h,), root):
                add(rows, ('raise', root, moved, b, c, v, a), column, value)
            for pair, value in source0.external_roots('form', (b, c), root):
                add(rows, ('raise', root, h, *pair, v, a), column, value)
            moved = spin.vector_raise(v, root)
            if moved:
                add(rows, ('raise', root, h, b, c, moved[0], a), column, moved[1])
            moved = spin.spin_raise(a, root)
            if moved is not None:
                add(rows, ('raise', root, h, b, c, v, moved), column, 1)
        if len({h, b, c}) == 3:
            add(rows, ('hook_wedge', *sorted((h, b, c)), v, a), column,
                permutation_sign((h, b, c)))
        add(rows, ('hook_trace', c, v, a), column, metric2(h, b))
        add(rows, ('hook_trace', b, v, a), column, -metric2(h, c))
        for output in range(16):
            add(rows, ('physical_gamma_trace', h, b, c, output), column,
                gamma[v][output][a])
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected, (weight, len(columns), rank, len(basis))
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = [[[list(columns[j]), value] for j, value in enumerate(vector) if value]
                for vector in basis]
    return {'weight_doubled': list(weight), 'ambient_columns': len(columns),
            'constraint_rows': len(rows), 'exact_rank': rank,
            'basis_dimension': len(basis),
            'support_sizes': [len(x) for x in supports], 'basis': supports}


def main():
    gamma_data = json.loads(GAMMA.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert gamma_data['passed'] and inventory['passed']
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_data['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    counts = {tuple(row[:4]): row[4] for row in inventory[
        'hook_parent_results']['429']['by_radical_degree'][3]['matched_irreps']}
    assert [counts[w] for w in WEIGHTS] == [14, 10]
    blocks = [solve(weight, counts[weight], gamma) for weight in WEIGHTS]
    report = {
        'schema': 'hook429_k3_odd_highest_v1', 'passed': True,
        'blocks': blocks,
        'boundary': 'Complete abstract k3 odd-factor highest spaces of weights 3,1,1,1 and 3,3,1,1. Physical frame, radical pairing and all operator bands remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (GAMMA, INVENTORY, Path(spin.__file__),
                          Path(source0.__file__),
                          Path(metric2.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shapes': [(x['ambient_columns'], x['exact_rank'],
                                  x['basis_dimension']) for x in blocks],
                      'supports': [x['support_sizes'] for x in blocks]}))


if __name__ == '__main__':
    main()
