#!/usr/bin/env python3
"""Seal all corrected old k6 images on the 96-row grade-five guard."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_t4_s2_old_k6_complete_grade5_audit_v1.json'
COUNTS = {'36': 24, '84p': 32, '84n': 32, '126': 30}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    bindings = {Path(__file__)}
    summary = {}
    for branch, count in COUNTS.items():
        seen = set()
        active = set()
        for path in sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_*_v2.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['target_keys'] == 96
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                columns = json.load(handle)['columns']
            assert len(columns) == len(receipt['copies'])
            for item in columns:
                copy = item['copy']
                assert copy in receipt['copies'] and copy not in seen
                seen.add(copy)
                if item['rows']:
                    active.add(copy)
            assert receipt['nonzero_columns'] == sum(bool(item['rows'])
                                                     for item in columns)
        assert seen == set(range(count))
        if branch in ('36', '126'):
            assert not active
        else:
            assert active == seen
        summary[branch] = {'copies': count, 'nonzero_images': len(active)}
    report = {
        'schema': 'coupled-vector-320-t4-s2-old-k6-complete-grade5-audit-v1',
        'passed': True,
        'source_copies': sum(COUNTS.values()),
        'target_grade5_keys': 96,
        'branches': summary,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Complete old k6 source inventory only on the fixed 96-row '
                     'grade-five guard. Zero images are not global zeros; '
                     'vector k6, other targets, and physical constraints '
                     'are not asserted here.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'branches': summary}), flush=True)


if __name__ == '__main__':
    main()
