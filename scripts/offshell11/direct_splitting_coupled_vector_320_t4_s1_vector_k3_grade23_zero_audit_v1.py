#!/usr/bin/env python3
"""Bind the six vector-parent k3 zero images on recorded grade-two/three rows."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_t4_s1_vector_k3_grade23_zero_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    bindings = [Path(__file__)]
    scales = []
    for copy in range(6):
        path = BASE/f'coupled_vector_320_t4_s1_vector_k3_vector9_copy{copy}_grade23_probe_v1.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['copy'] == copy
        assert receipt['grade2_target_keys'] == 9105
        assert receipt['grade3_target_keys'] == 26792
        assert receipt['filtered_source_keys'] == 0
        assert receipt['nonzero_by_grade'] == {'2': 0, '3': 0}
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            assert not json.load(handle)['rows']
        bindings.extend((path, payload))
        scales.append(receipt['integer_source_scale'])
    report = {
        'schema': 'coupled-vector-320-t4-s1-vector-k3-grade23-zero-audit-v1',
        'passed': True, 'vector9_copies': 6, 'integer_source_scales': scales,
        'zero_on_recorded_grade2_rows': True,
        'zero_on_recorded_grade3_rows': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'All six theta-eight vector-nine k3 channels have no filtered source mask feeding the originally nonzero sampled grade-two/three rows. This does not assert zero on initially zero rows or the full target.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
