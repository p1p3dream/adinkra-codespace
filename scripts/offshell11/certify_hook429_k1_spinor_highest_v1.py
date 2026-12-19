#!/usr/bin/env python3
"""Exact degree-one hook429 times physical128 Spin(9) spinor highest space."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
GAMMA = OLD / 'coupled_vector_320_abstract_spin9_gamma_v1.json'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k1_spinor_highest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metric2(a, b):
    if a < 9 and b < 9:
        return 4 if a == b == 4 else 2 * int(a + b == 8)
    return 2 * int((a, b) in ((9, 10), (10, 9)))


def permutation_sign(items):
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i + 1, len(items))) % 2 else 1


def main():
    gamma_data = json.loads(GAMMA.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert gamma_data['passed'] and inventory['passed']
    assert inventory['hook_parent_results']['429']['by_radical_degree'][1][
        'new_scalar_source_lines'] == 9
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_data['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    weight = spin.sw(0)
    columns = [(h, b, c, v, a)
               for h in range(11)
               for b, c in itertools.combinations(range(11), 2)
               for v in range(9) for a in range(16)
               if all(source0.weight((h, b, c))[i] + spin.vw(v)[i] +
                      spin.sw(a)[i] == weight[i] for i in range(4))]
    assert len(columns) == 1251
    rows = defaultdict(dict)
    for column, (h, b, c, v, a) in enumerate(columns):
        for root in range(4):
            for (moved,), coefficient in source0.external_roots('vector', (h,), root):
                add(rows, ('raise', root, moved, b, c, v, a), column, coefficient)
            for moved, coefficient in source0.external_roots('form', (b, c), root):
                add(rows, ('raise', root, h, *moved, v, a), column, coefficient)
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
    if len(basis) != 9:
        for labels in [('raise',), ('raise', 'physical_gamma_trace'),
                       ('raise', 'physical_gamma_trace', 'hook_wedge'),
                       ('raise', 'physical_gamma_trace', 'hook_trace')]:
            limited = {key: row for key, row in rows.items() if key[0] in labels}
            interim_rank, interim_basis = exact_kernel(limited, len(columns))
            print('diagnostic', labels, interim_rank, len(interim_basis), flush=True)
    assert len(basis) == 9, (rank, len(basis))
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = [[[list(columns[j]), value] for j, value in enumerate(vector) if value]
                for vector in basis]
    mutated = basis[0].copy()
    changed = next(j for j, value in enumerate(mutated) if value)
    mutated[changed] += 1
    assert any(sum(value * mutated[j] for j, value in row.items())
               for row in rows.values())
    report = {
        'schema': 'hook429_k1_spinor_highest_v1',
        'passed': True,
        'weight_doubled': list(weight),
        'ambient_weight_columns': len(columns),
        'constraint_rows': len(rows),
        'exact_rank': rank,
        'basis_dimension': len(basis),
        'support_sizes': [len(x) for x in supports],
        'basis': supports,
        'mutation_detected': True,
        'boundary': 'Complete abstract Spin(9) spinor-highest space in H429 tensor physical128 under stated null metric. Radical pairing, physical-frame normalization, hook operator entries, and old-image overlap remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (GAMMA, INVENTORY, Path(spin.__file__),
                          Path(source0.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': rank, 'support_sizes': report['support_sizes']}))


if __name__ == '__main__':
    main()
