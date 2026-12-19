#!/usr/bin/env python3
"""Exact 14-channel vector-parent theta6 highest inventory."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_theta6_highest_v1.json'
EXPECTED = {
    0: {'scalar': 0, 'vector9': 0},
    1: {'scalar': 0, 'vector9': 1},
    2: {'scalar': 0, 'vector9': 2},
    3: {'scalar': 2, 'vector9': 4},
    4: {'scalar': 0, 'vector9': 2},
    5: {'scalar': 0, 'vector9': 1},
    6: {'scalar': 0, 'vector9': 0},
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    low.EXPECTED[6] = EXPECTED
    modules = {}
    for k in (1, 2, 3):
        modules[str(k)] = {}
        for label, target in low.TARGETS.items():
            if EXPECTED[k][label]:
                modules[str(k)][label] = low.solve(6, k, label, target)
                print('solved', k, label, flush=True)
    for k in (4, 5):
        prior = modules[str(6-k)]
        modules[str(k)] = {}
        for label, item in prior.items():
            basis = [[[active, radical, coefficient]
                      for radical, active, coefficient in seed]
                     for seed in item['basis']]
            assert len(basis) == EXPECTED[k][label]
            modules[str(k)][label] = {
                'multiplicity': len(basis), 'basis': basis,
                'factor_swap_from_radical_degree': 6-k,
            }
    physical = sum((2 if label == 'scalar' else 1) * item['multiplicity']
                   for block in modules.values() for label, item in block.items())
    assert physical == 14
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-highest-v1',
        'passed': True,
        'degree': 6,
        'expected_multiplicities': EXPECTED,
        'modules': modules,
        'physical_source_channels': physical,
        'factor_swap_proof': ('The two 16-spinor factors have identical '
                              'raising actions. Their interchange maps '
                              'radical grade k to 6-k and conjugates the '
                              'raising matrix by basis permutations.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (Path(low.__file__), Path(__file__))},
        'boundary': ('Exact abstract highest bases and character counts. '
                     'Vector lowering, physical source assembly, projected '
                     'image rank, and gauge/physical tests remain separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'physical_channels': physical}))


if __name__ == '__main__':
    main()
