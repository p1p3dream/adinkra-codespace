#!/usr/bin/env python3
"""Bind all zero old-k4 families on the 96 s2 grade-four holdout keys."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
STEM = 'coupled_vector_320_t4_s2_grade4_holdout'
GROUPS = {
    '36': ((0, 3), (3, 8), (8, 12), (12, 16), (16, 20), (20, 24)),
    '84n': ((0, 3), (3, 8), (8, 12), (12, 16), (16, 20),
            (20, 24), (24, 28), (28, 32)),
    '126': ((0, 3), (3, 7), (7, 10), (10, 14), (14, 18),
            (18, 20), (20, 22), (22, 24), (24, 26), (26, 28), (28, 30)),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    bindings = {Path(__file__)}
    branches = {}
    for branch, groups in GROUPS.items():
        copies = []
        reports = []
        for start, stop in groups:
            name = (f'{STEM}_k4_84_84n_{start}_{stop}_v1.json' if branch == '84n'
                    else f'{STEM}_k4_old_{branch}_{start}_{stop}_v1.json')
            path = BASE / name
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['copies'] == list(range(start, stop))
            assert receipt['holdout_keys'] == 96
            assert receipt['nonzero_columns'] == 0
            assert receipt['nonzero_rows_by_copy'] == [0] * (stop - start)
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            with gzip.open(payload, 'rt') as handle:
                data = json.load(handle)
            assert [item['copy'] for item in data['columns']] == list(range(start, stop))
            assert all(not item['rows'] for item in data['columns'])
            bindings.update((path, payload))
            copies.extend(receipt['copies'])
            reports.append({'group': [start, stop],
                            'receipt_sha256': sha(path),
                            'payload_sha256': sha(payload),
                            'source_keys': receipt['source_keys'],
                            'forward_records': receipt['forward_records']})
        assert copies == list(range({'36': 24, '84n': 32, '126': 30}[branch]))
        branches[branch] = {'copies': len(copies), 'groups': reports}
    output = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-k4-zero-binder-v1',
        'passed': True,
        'target_keys': 96,
        'zero_old_k4_columns': 86,
        'branches': branches,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'All 24 old k4 36, 32 old k4 84n and 30 old k4 126 images vanish on the specified 96 grade-four holdout keys. No all-selected or full-target vanishing is claimed.',
    }
    path = BASE / f'{STEM}_k4_zero_binder_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)),
                      'sha256': sha(path), 'zero_columns': 86}))


if __name__ == '__main__':
    main()
