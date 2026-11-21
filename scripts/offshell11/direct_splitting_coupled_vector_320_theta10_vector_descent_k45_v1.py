#!/usr/bin/env python3
"""Exact Spin9 descent of theta-ten k4/k5 vector9 highest sources."""

import argparse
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


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('k', type=int, choices=(4, 5))
    args = parser.parse_args()
    highest_path = BASE/f'coupled_vector_320_theta10_highest_k{args.k}_vector9_v1.json'
    out = BASE/f'coupled_vector_320_theta10_vector_descent_k{args.k}_v1.json'
    payload = out.with_suffix('.json.gz')
    assert not out.exists() and not payload.exists()
    highest = json.loads(highest_path.read_text())
    count = 10 if args.k == 4 else 13
    assert highest['passed'] and highest['multiplicity'] == count
    seeds = [{(tuple(rad), tuple(act)): Fraction(value)
              for rad, act, value in basis}
             for basis in highest['basis']]
    rows, dependent = vector.descend_vector(seeds)
    assert len(rows) == 9 and all(len(row) == count for row in rows)
    with payload.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-theta10-vector-descent-k45-payload-v1',
                                 'radical_degree': args.k, 'rows': rows}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-theta10-vector-descent-k45-v1',
        'passed': True, 'source_radical_degree': args.k, 'copies': count,
        'dependent_lowering_paths_checked': dependent,
        'source_support_by_copy': [sum(len(row[j]) for row in rows)
                                   for j in range(count)],
        'payload': str(payload.relative_to(ROOT)), 'payload_sha256': sha(payload),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     (highest_path, Path(vector.__file__), Path(__file__))},
        'boundary': 'Exact abstract vector9 descent only. Physical projected source image and full fourth-order repair remain separate.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'source_support_by_copy': report['source_support_by_copy'],
                      'payload_bytes': payload.stat().st_size}), flush=True)


if __name__ == '__main__':
    main()
