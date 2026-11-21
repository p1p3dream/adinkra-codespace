#!/usr/bin/env python3
"""Bind all old-84 k3 zero images on the recorded grade-two/three rows."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_s1_old_k3_84_grade23_zero_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    bindings = [Path(__file__)]
    covered = set()
    for start in (0, 5, 10, 15):
        for grade in (2, 3):
            path = BASE/f'coupled_vector_320_t4_s1_grade{grade}_old_k3_84_{start}_{start+5}_probe_v1.json'
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['copies'] == list(range(start, start+5))
            payload = ROOT/receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.extend((path, payload))
            with gzip.open(payload, 'rt') as handle:
                columns = json.load(handle)['columns']
            assert len(columns) == 10
            for col in columns:
                key = (grade, col['branch'], col['copy'])
                assert key not in covered and not col['rows']
                covered.add(key)
    assert len(covered) == 80
    report = {
        'schema': 'coupled-vector-320-t4-s1-old-k3-84-grade23-zero-audit-v1',
        'passed': True, 'source_channels': 40,
        'zero_on_recorded_grade2_rows': True,
        'zero_on_recorded_grade3_rows': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'All 40 old-84 k3 channels vanish only on the originally nonzero sampled grade-two/three rows. Initially zero rows and full target remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
