#!/usr/bin/env python3
"""Exact degree-eight hook429 even-factor highest bases."""

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
from certify_hook429_k2_even_highest_v1 import solve


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k8_even_highest_v1.json'
WEIGHTS = ((0, 0, 0, 0), (2, 0, 0, 0), (2, 2, 2, 0),
           (2, 2, 2, 2), (4, 0, 0, 0), (4, 2, 2, 0),
           (4, 2, 2, 2), (4, 4, 0, 0), (4, 4, 2, 0),
           (6, 0, 0, 0), (6, 2, 2, 0), (6, 2, 2, 2), (8, 0, 0, 0))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    inventory = json.loads(INVENTORY.read_text())
    assert inventory['passed']
    counts = {tuple(row[:4]): row[4] for row in inventory[
        'hook_parent_results']['429']['by_radical_degree'][8]['matched_irreps']}
    assert [counts[w] for w in WEIGHTS] == [2, 7, 7, 7, 7, 8, 5, 3, 3, 5, 3, 1, 2]
    blocks = [solve(weight, counts[weight]) for weight in WEIGHTS]
    report = {
        'schema': 'hook429_k8_even_highest_v1', 'passed': True,
        'blocks': blocks,
        'boundary': 'Complete abstract degree-eight hook429 even-factor highest bases. Physical-frame and operator bands remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (INVENTORY, Path(source0.__file__),
                          Path(solve.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shapes': [(x['ambient_columns'], x['exact_rank'],
                                  x['basis_dimension']) for x in blocks]}))


if __name__ == '__main__':
    main()
