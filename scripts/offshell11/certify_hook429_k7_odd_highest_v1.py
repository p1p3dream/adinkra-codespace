#!/usr/bin/env python3
"""Exact degree-seven hook429 odd-factor highest bases."""

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
from certify_hook429_k3_odd_highest_v1 import solve


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
GAMMA = OLD / 'coupled_vector_320_abstract_spin9_gamma_v1.json'
INVENTORY = BASE / 'scalar_inventory_v1.json'
OUT = BASE / 'hook429_k7_odd_highest_v1.json'
WEIGHTS = ((1, 1, 1, 1), (3, 1, 1, 1), (3, 3, 1, 1),
           (3, 3, 3, 1), (5, 1, 1, 1), (5, 3, 1, 1),
           (5, 3, 3, 1), (7, 1, 1, 1))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    gamma_data = json.loads(GAMMA.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert gamma_data['passed'] and inventory['passed']
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_data['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    counts = {tuple(row[:4]): row[4] for row in inventory[
        'hook_parent_results']['429']['by_radical_degree'][7]['matched_irreps']}
    assert [counts[w] for w in WEIGHTS] == [9, 14, 10, 3, 10, 6, 1, 3]
    blocks = [solve(weight, counts[weight], gamma) for weight in WEIGHTS]
    report = {
        'schema': 'hook429_k7_odd_highest_v1', 'passed': True,
        'blocks': blocks,
        'boundary': 'Complete abstract degree-seven hook429 odd-factor highest bases. Physical-frame and operator bands remain open.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (GAMMA, INVENTORY, Path(source0.__file__),
                          Path(solve.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shapes': [(x['ambient_columns'], x['exact_rank'],
                                  x['basis_dimension']) for x in blocks]}))


if __name__ == '__main__':
    main()
