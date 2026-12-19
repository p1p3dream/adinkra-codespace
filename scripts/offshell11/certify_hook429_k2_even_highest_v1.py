#!/usr/bin/env python3
"""Exact 36 and 84 highest bases in hook429 times physical44+84."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel
from certify_hook429_k1_spinor_highest_v1 import metric2, permutation_sign


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k2_even_highest_v1.json'
WEIGHTS = ((2, 2, 0, 0), (2, 2, 2, 0))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trace44(axes):
    return 2 if axes == (4, 4) else 1 if sum(axes) == 8 else 0


def solve(weight, expected):
    physicals = [('44', axes) for axes in
                 itertools.combinations_with_replacement(range(9), 2)]
    physicals += [('84', axes) for axes in itertools.combinations(range(9), 3)]
    columns = [(h, b, c, kind, axes)
               for h in range(11)
               for b, c in itertools.combinations(range(11), 2)
               for kind, axes in physicals
               if all(source0.weight((h, b, c))[i] + source0.weight(axes)[i]
                      == weight[i] for i in range(4))]
    rows = defaultdict(dict)
    for col, (h, b, c, kind, axes) in enumerate(columns):
        for root in range(4):
            for (moved,), value in source0.external_roots('vector', (h,), root):
                add(rows, ('raise', root, moved, b, c, kind, axes), col, value)
            for pair, value in source0.external_roots('form', (b, c), root):
                add(rows, ('raise', root, h, *pair, kind, axes), col, value)
            for moved, value in source0.physical_roots(kind, axes, root):
                add(rows, ('raise', root, h, b, c, kind, moved), col, value)
        if len({h, b, c}) == 3:
            add(rows, ('hook_wedge', *sorted((h, b, c)), kind, axes), col,
                permutation_sign((h, b, c)))
        add(rows, ('hook_trace', c, kind, axes), col, metric2(h, b))
        add(rows, ('hook_trace', b, kind, axes), col, -metric2(h, c))
        if kind == '44':
            add(rows, ('physical44_trace', h, b, c), col, trace44(axes))
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected, (weight, len(columns), rank, len(basis))
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = [[[list((h, b, c)), kind, list(axes), value]
                 for (h, b, c, kind, axes), value in zip(columns, vector) if value]
                for vector in basis]
    return {'weight_doubled': list(weight),
            'ambient_columns': len(columns), 'constraint_rows': len(rows),
            'exact_rank': rank, 'basis_dimension': len(basis),
            'support_sizes': [len(x) for x in supports], 'basis': supports}


def main():
    inventory = json.loads(INVENTORY.read_text())
    assert inventory['passed']
    counts = {tuple(row[:4]): row[4] for row in inventory[
        'hook_parent_results']['429']['by_radical_degree'][2]['matched_irreps']}
    assert [counts[w] for w in WEIGHTS] == [9, 7]
    blocks = [solve(weight, counts[weight]) for weight in WEIGHTS]
    report = {
        'schema': 'hook429_k2_even_highest_v1',
        'passed': True,
        'blocks': blocks,
        'boundary': 'Complete abstract 36 and 84 highest spaces in H429 tensor physical44+84. Radical coevaluation, physical frame, hook operator and neighboring bands remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (INVENTORY, Path(source0.__file__), Path(spin.__file__),
                          Path(metric2.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shapes': [(x['ambient_columns'], x['exact_rank'],
                                  x['basis_dimension']) for x in blocks],
                      'support_sizes': [x['support_sizes'] for x in blocks]}))


if __name__ == '__main__':
    main()
