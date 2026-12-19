#!/usr/bin/env python3
"""Compact exact-image inventory for the thirteen vector-parent k5 vector9 copies."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_s1_k5_vector9_image_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    entries = []
    bindings = [Path(__file__)]
    for copy in range(13):
        path = BASE/f'coupled_vector_320_t4_s1_vector9_k5_copy{copy}_targeted4_v1.json'
        receipt = json.loads(path.read_text())
        payload = ROOT/receipt['payload']
        assert receipt['passed'] and receipt['copy'] == copy
        assert receipt['source_radical_degree'] == 5
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        assert len(rows) == receipt['nonzero_targeted_grade4_image_keys']
        assert len({tuple(row[:3]) for row in rows}) == len(rows)
        entries.append({'copy': copy, 'receipt': str(path.relative_to(ROOT)),
                        'receipt_sha256': sha(path),
                        'integer_source_scale': receipt['integer_source_scale'],
                        'filtered_source_keys': receipt['filtered_source_keys'],
                        'targeted_forward_records': receipt['targeted_forward_records'],
                        'nonzero_image_rows': len(rows)})
        bindings.extend((path, payload))
    report = {
        'schema': 'coupled-vector-320-t4-s1-k5-vector9-image-manifest-v1',
        'passed': True, 'copies': 13, 'entries': entries,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact images only on the 44,529 recorded nonzero grade-four residual rows. This inventory does not establish span, off-support cancellation or full fourth-order closure.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'copies': 13, 'supports': [x['nonzero_image_rows'] for x in entries]}), flush=True)


if __name__ == '__main__':
    main()
