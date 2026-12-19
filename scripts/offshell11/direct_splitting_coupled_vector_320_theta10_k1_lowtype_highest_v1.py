#!/usr/bin/env python3
"""Exact low-type theta-ten k1 vector-parent highest spaces."""

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE/'coupled_vector_320_theta10_character_v1.json'
OUT = BASE/'coupled_vector_320_theta10_highest_k1_lowtype_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['passed']
    expected = character['theta10_vector_by_radical_degree'][1]
    assert expected['scalar_copies'] == 1
    assert expected['vector9_copies'] == 2
    low.EXPECTED[10] = {1: {'scalar': 1, 'vector9': 2}}
    start = time.monotonic()
    modules = {label: low.solve(10, 1, label, low.TARGETS[label])
               for label in ('scalar', 'vector9')}
    report = {'schema': 'coupled-vector-320-theta10-k1-lowtype-highest-v1',
              'passed': True, 'degree': 10, 'radical_degree': 1,
              'modules': modules, 'elapsed_seconds': time.monotonic()-start,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (CHAR, Path(low.__file__), Path(__file__))},
              'boundary': 'Exact abstract k1 highest spaces only. Physical source image, fourth-order correction, and off-shell gates remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'counts': {label: item['multiplicity'] for label, item in modules.items()},
                      'weight_columns': {label: item['weight_columns'] for label, item in modules.items()},
                      'elapsed_seconds': report['elapsed_seconds']}), flush=True)


if __name__ == '__main__':
    main()
