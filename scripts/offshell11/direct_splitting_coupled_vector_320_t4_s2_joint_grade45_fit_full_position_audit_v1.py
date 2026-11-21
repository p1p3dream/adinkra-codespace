#!/usr/bin/env python3
"""Check every half-position grade-four image used by the 216-column fit."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SCREEN = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_dc59525e5497_v2.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_dc59525e5497_v2_exact_v2.json'
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_full_position_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def columns(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['target_keys'] == 96
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)['columns']


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    fit = json.loads(FIT.read_text())
    assert screen['passed'] and screen['columns'] == 216
    assert fit['passed'] and fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert fit['screen'] == str(SCREEN.relative_to(ROOT))
    old_paths = sorted(ROOT / path for path in screen['bindings']
                       if 'grade4_holdout_old_k5_' in path
                       and path.endswith('_v1.json'))
    assert len(old_paths) == 12
    bindings = {Path(__file__), SCREEN, FIT}
    compared = []
    for path in old_paths:
        assert sha(path) == screen['bindings'][str(path.relative_to(ROOT))]
        corrected = Path(str(path).replace('_v1.json', '_v2.json'))
        before = columns(path, bindings)
        after = columns(corrected, bindings)
        assert len(before) == len(after)
        for old, new in zip(before, after):
            assert old['copy'] == new['copy']
            assert old['integer_source_scale'] == new['integer_source_scale']
            assert old['rows'] == new['rows']
            compared.append([path.name, old['copy']])
    assert len(compared) == 34
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-full-position-audit-v1',
        'passed': True,
        'fit': str(FIT.relative_to(ROOT)),
        'original_receipts': len(old_paths),
        'compared_old_k5_columns': len(compared),
        'row_for_row_identical': True,
        'comparisons': compared,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Establishes that the 216-column exact 192-coordinate fit '
                     'is unchanged by replacing its half-position old k5 '
                     'grade-four image receipts with full-32-position images. '
                     'No other-coordinate or global image claim.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'compared_columns': len(compared)}), flush=True)


if __name__ == '__main__':
    main()
