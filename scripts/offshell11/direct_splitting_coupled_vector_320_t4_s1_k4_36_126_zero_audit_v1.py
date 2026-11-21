#!/usr/bin/env python3
"""Bind zero residual-row images of all old k4 36 and 126 source copies."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_s1_k4_36_126_zero_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    bindings = [Path(__file__)]
    support = {}
    for branch, count in (('36', 24), ('126', 30)):
        values = []
        for copy in range(count):
            path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            receipt = json.loads(path.read_text())
            payload = ROOT/receipt['payload']
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['copy'] == copy and sha(payload) == receipt['payload_sha256']
            with gzip.open(payload, 'rt') as handle:
                assert json.load(handle)['rows'] == []
            assert receipt['nonzero_targeted_grade4_image_keys'] == 0
            values.append(receipt['filtered_source_keys'])
            bindings.extend((path, payload))
        support[branch] = values
    report = {
        'schema': 'coupled-vector-320-t4-s1-k4-36-126-zero-audit-v1',
        'passed': True, 'copies': {'36': 24, '126': 30},
        'zero_images': 54, 'filtered_source_keys_by_branch': support,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'All 54 old k4 36/126 channels vanish only on the 44,529 recorded nonzero grade-four residual rows. Grade-three and off-support images are not asserted zero.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'zero_images': 54}), flush=True)


if __name__ == '__main__':
    main()
