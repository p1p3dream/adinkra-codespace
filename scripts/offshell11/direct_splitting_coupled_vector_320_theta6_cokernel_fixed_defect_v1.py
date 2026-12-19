#!/usr/bin/env python3
"""Exact cokernel response on the fixed-null second-order defect."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
COVECTOR = BASE / 'coupled_vector_320_theta6_cokernel_covector_v1.json'
FRAME = BASE / 'coupled_vector_320_theta5_target_pivots_v1.json'
DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_vector_320_theta6_cokernel_fixed_defect_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    covector = json.loads(COVECTOR.read_text())
    frame = json.loads(FRAME.read_text())
    assert covector['passed'] and frame['passed']
    with gzip.open(DEFECT, 'rt') as handle:
        payload = json.load(handle)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in payload['rows']}
    re = im = hits = 0
    for weight, row in zip(covector['primitive_covector'],
                           frame['paired_physical_rows']):
        if not weight:
            continue
        mask = row['physical_mask']
        for flat, wr, wi in row['covector']:
            a, alpha = divmod(flat, 32)
            x, y = defect.get((a, alpha, mask), (0, 0))
            re += weight * (wr*x-wi*y)
            im += weight * (wr*y+wi*x)
            hits += bool(x or y)
    assert hits and (re, im) == (0, 0)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-cokernel-fixed-defect-v1',
        'passed': True,
        'defect_integer_scale': payload['integer_scale'],
        'nonzero_defect_coordinate_hits': hits,
        'primitive_cokernel_response': [re, im],
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (COVECTOR, FRAME, DEFECT, Path(__file__))},
        'boundary': ('Consistency check for one already liftable second-order '
                     'defect. Zero response does not prove the correction '
                     'exists by itself, nor settle other defects or physical '
                     'quotients.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'hits': hits, 'response': [re, im]}))


if __name__ == '__main__':
    main()
