#!/usr/bin/env python3
"""Descend both theta-ten k1 vector9 highest seeds."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta4_separator_v2 as vector

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE/'coupled_vector_320_theta10_highest_k1_lowtype_v1.json'
OUT = BASE/'coupled_vector_320_theta10_vector_descent_k1_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest['passed'] and highest['modules']['vector9']['multiplicity'] == 2
    seeds = [{(tuple(rad), tuple(act)): Fraction(value)
              for rad, act, value in basis}
             for basis in highest['modules']['vector9']['basis']]
    rows, dependent = vector.descend_vector(seeds)
    assert len(rows) == 9 and all(len(row) == 2 for row in rows)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-theta10-k1-vector-descent-payload-v1',
                                 'rows': rows}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-theta10-k1-vector-descent-v1',
              'passed': True, 'source_radical_degree': 1, 'copies': 2,
              'dependent_lowering_paths_checked': dependent,
              'source_support_by_copy': [sum(len(row[j]) for row in rows)
                                         for j in range(2)],
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (HIGHEST, Path(vector.__file__), Path(__file__))},
              'boundary': 'Exact abstract vector9 descent only. Physical derivative image and fourth-order lift remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support_by_copy': report['source_support_by_copy'],
                      'payload_bytes': PAYLOAD.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
