#!/usr/bin/env python3
"""Bind all old 36/126 k4 zero images on recorded grade-three and grade-four rows."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
G4 = BASE/'coupled_vector_320_t4_s1_k4_36_126_zero_audit_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_k4_36_126_grade34_zero_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    prior = json.loads(G4.read_text())
    assert prior['passed'] and prior['zero_images'] == 54
    bindings = [Path(__file__), G4]
    covered = set()
    for branch, total in (('36', 24), ('126', 30)):
        for path in sorted(BASE.glob(f'coupled_vector_320_t4_s1_grade3_old_k4_{branch}_*_probe_v1.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed']
            payload = ROOT/receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.extend((path, payload))
            with gzip.open(payload, 'rt') as handle:
                data = json.load(handle)
            for column in data['columns']:
                key = (column['branch'], column['copy'])
                assert key not in covered and not column['rows']
                covered.add(key)
        assert {copy for b, copy in covered if b == branch} == set(range(total))
    assert len(covered) == 54
    report = {
        'schema': 'coupled-vector-320-t4-s1-k4-36-126-grade34-zero-audit-v1',
        'passed': True, 'columns': len(covered),
        'zero_on_recorded_grade3_rows': True,
        'zero_on_recorded_grade4_rows': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'The 54 old k4 36/126 source channels vanish on the originally nonzero sampled grade-three and grade-four rows only. Off-support rows and full target remain untested.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(covered)}))


if __name__ == '__main__':
    main()
