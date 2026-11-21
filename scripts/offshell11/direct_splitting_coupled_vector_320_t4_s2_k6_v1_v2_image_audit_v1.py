#!/usr/bin/env python3
"""Compare corrected and initial k6 selected images without trusting either screen."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_t4_s2_k6_v1_v2_image_audit_v1.json'
GROUPS = {
    '36': ((0, 1), (1, 5)),
    '84p': ((0, 1), (1, 5), (5, 9), (9, 13), (13, 17)),
    '84n': ((0, 1), (1, 5), (5, 9), (9, 13), (13, 17)),
    '126': ((0, 1), (1, 5)),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)['columns']


def main():
    assert not OUT.exists()
    bindings = {Path(__file__)}
    blocks = []
    for branch, groups in GROUPS.items():
        for start, stop in groups:
            stem = f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_{start}_{stop}'
            old = load(BASE / f'{stem}_v1.json', bindings)
            new = load(BASE / f'{stem}_v2.json', bindings)
            assert old == new
            blocks.append({'branch': branch, 'copies': [start, stop],
                           'columns': len(old), 'termwise_equal': True})
    for kind in ('scalar', 'vector9'):
        stem = f'coupled_vector_320_t4_s2_fresh_grade5_vector_k6_{kind}'
        old = load(BASE / f'{stem}_v1.json', bindings)
        new = load(BASE / f'{stem}_v2.json', bindings)
        assert old == new
        blocks.append({'branch': f'vector_{kind}', 'columns': len(old),
                       'termwise_equal': True})
    report = {
        'schema': 'coupled-vector-320-t4-s2-k6-v1-v2-image-audit-v1',
        'passed': True,
        'blocks': blocks,
        'columns_checked': sum(block['columns'] for block in blocks),
        'all_columns_termwise_equal': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Only the listed k6 channels on the fixed 96 grade-five '
                     'coordinates. Equality does not certify untested copies, '
                     'other grades or the full target. K5 v1 images differ and '
                     'remain withdrawn.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns_checked': report['columns_checked']}), flush=True)


if __name__ == '__main__':
    main()
