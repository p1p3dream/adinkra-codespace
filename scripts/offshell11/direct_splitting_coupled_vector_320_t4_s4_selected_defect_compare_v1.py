#!/usr/bin/env python3
"""Compare independent termwise and premerged pure-fourth selected defects."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
FIRST = BASE/'coupled_vector_320_t4_s4_selected_defect_v1.json'
MERGED = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_selected_defect_compare_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    first = json.loads(FIRST.read_text())
    merged = json.loads(MERGED.read_text())
    assert first['passed'] and merged['passed']
    assert first['common_integer_scale'] == merged['common_integer_scale']
    payloads = []
    rows = []
    for receipt in (first, merged):
        path = ROOT/receipt['payload']
        assert sha(path) == receipt['payload_sha256']
        with gzip.open(path, 'rt') as handle:
            payload = json.load(handle)
        assert payload['integer_scale'] == first['common_integer_scale']
        assert len(payload['rows']) == receipt['selected_nonzero_target_keys']
        payloads.append(path)
        rows.append(payload['rows'])
    assert rows[0] == rows[1]
    report = {'schema': 'coupled-vector-320-t4-s4-selected-defect-compare-v1',
              'passed': True,
              'common_integer_scale': first['common_integer_scale'],
              'selected_nonzero_target_keys': len(rows[0]),
              'selected_nonzero_by_radical_grade': first['selected_nonzero_by_radical_grade'],
              'termwise_source_records': first['source_records'],
              'merged_source_records': merged['source_records'],
              'termwise_forward_records': first['forward_records'],
              'merged_forward_records': merged['forward_records'],
              'all_selected_gaussian_integer_rows_identical': True,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (FIRST, MERGED, *payloads, Path(__file__))},
              'boundary': 'Two exact selected-coordinate defects agree. The full-coordinate defect and fourth-order correction image remain untested.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'selected_nonzero': len(rows[0]),
                      'forward_record_reduction': first['forward_records']/merged['forward_records']}))


if __name__ == '__main__':
    main()
