#!/usr/bin/env python3
"""Exact vector9 theta-ten k9 highest basis for fourth-order dual screening."""

import hashlib
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_lowtype_highest_v1 as low

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE / 'coupled_vector_320_theta10_character_v1.json'
OUT = BASE / 'coupled_vector_320_theta10_highest_k9_vector9_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['passed']
    count = character['theta10_vector_by_radical_degree'][9]['vector9_copies']
    assert count == 2
    low.EXPECTED[10] = {9: {'vector9': count}}
    start = time.monotonic()
    result = low.solve(10, 9, 'vector9', low.TARGETS['vector9'])
    result.update({'schema': 'coupled-vector-320-theta10-k9-vector-highest-v1',
                   'passed': True, 'degree': 10, 'radical_degree': 9,
                   'external_type': 'vector9', 'elapsed_seconds': time.monotonic()-start,
                   'bindings': {str(path.relative_to(ROOT)): sha(path)
                                for path in (CHAR, Path(low.__file__), Path(__file__))},
                   'boundary': 'Exact abstract highest basis only. External vector descent, physical derivative image, and fourth-order lift remain separate.'})
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'weight_columns': result['weight_columns'],
                      'raising_rows': result['raising_rows'],
                      'supports': [len(seed) for seed in result['basis']],
                      'elapsed_seconds': result['elapsed_seconds']}), flush=True)


if __name__ == '__main__':
    main()
