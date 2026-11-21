#!/usr/bin/env python3
"""Bind all corrected old k5 84 images on the two 96-row guards."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_t4_s2_old_k5_84_complete_guard_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    bindings = {Path(__file__)}
    summary = {}
    for grade in ('grade4_holdout', 'fresh_grade5'):
        summary[grade] = {}
        for branch in ('84p', '84n'):
            seen, active = set(), set()
            for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s2_{grade}_old_k5_{branch}_*_v2.json')):
                receipt = json.loads(path.read_text())
                assert receipt['passed'] and receipt['branch'] == branch
                assert receipt['target_keys'] == 96
                payload = ROOT / receipt['payload']
                assert sha(payload) == receipt['payload_sha256']
                bindings.update((path, payload))
                with gzip.open(payload, 'rt') as handle:
                    columns = json.load(handle)['columns']
                assert len(columns) == len(receipt['copies'])
                assert receipt['nonzero_columns'] == sum(bool(item['rows'])
                                                         for item in columns)
                for item in columns:
                    copy = item['copy']
                    assert copy in receipt['copies'] and copy not in seen
                    seen.add(copy)
                    if item['rows']:
                        active.add(copy)
            assert seen == set(range(34))
            summary[grade][branch] = {'copies': len(seen),
                                      'nonzero_images': len(active),
                                      'active_copies': sorted(active)}
    report = {
        'schema': 'coupled-vector-320-t4-s2-old-k5-84-complete-guard-audit-v1',
        'passed': True,
        'physical_source_copies': 68,
        'target_grade4_keys': 96,
        'target_grade5_keys': 96,
        'branches': summary,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Complete corrected copywise old k5 84 images on only '
                     'the named 96-plus-96 target coordinates. A zero image '
                     'here is not a source-independent structural zero, nor '
                     'a global zero.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'branches': summary}), flush=True)


if __name__ == '__main__':
    main()
