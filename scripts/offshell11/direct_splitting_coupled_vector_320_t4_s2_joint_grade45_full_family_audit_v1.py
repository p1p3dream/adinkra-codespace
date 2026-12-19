#!/usr/bin/env python3
"""Bind complete k5/k6 physical inventory to the two-grade exact gate."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
EXPECTED = {
    'old_k5': {'36': 24, '84p': 34, '84n': 34, '126': 38},
    'old_k6': {'36': 24, '84p': 32, '84n': 32, '126': 30},
    'vector_k5': {'vector9': 13},
    'vector_k6': {'scalar': 4, 'vector9': 10},
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zero_scalar(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['target_keys'] == 96
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        columns = json.load(handle)['columns']
    assert len(columns) == 10
    assert {(item['copy'], item['null_leg']) for item in columns} == {
        (copy, leg) for copy in range(5) for leg in (0, 1)}
    assert not any(item['rows'] for item in columns)
    return {str(path.relative_to(ROOT)): sha(path),
            str(payload.relative_to(ROOT)): sha(payload)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('screen', type=Path)
    parser.add_argument('exact', type=Path)
    args = parser.parse_args()
    screen_path = ROOT / args.screen
    exact_path = ROOT / args.exact
    screen = json.loads(screen_path.read_text())
    exact = json.loads(exact_path.read_text())
    assert screen['passed'] and exact['passed']
    assert screen['schema'] == 'coupled-vector-320-t4-s2-joint-grade45-incremental-v2'
    assert exact['screen'] == str(screen_path.relative_to(ROOT))
    assert exact['source_columns'] == screen['columns'] == 275
    for family, branches in EXPECTED.items():
        for branch, count in branches.items():
            seen = screen['coverage'][family][branch]
            if isinstance(seen, int):
                assert seen == count
            else:
                assert sorted(seen) == list(range(count))
    assert len(screen['column_labels']) == len(set(screen['column_labels'])) == 275
    assert all('_v2.json' in path for path in screen['bindings']
               if 'grade4_holdout_old_k5_' in path or 'fresh_grade5_old_k5_' in path)
    assert exact['mode'] in ('exact_fit', 'exact_dual')
    assert (exact['exact_zero'] if exact['mode'] == 'exact_fit'
            else exact['exact_exclusion'])
    scalar4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_scalar_k5_v2.json'
    scalar5 = BASE / 'coupled_vector_320_t4_s2_fresh_grade5_vector_k5_scalar_v1.json'
    bindings = {str(screen_path.relative_to(ROOT)): sha(screen_path),
                str(exact_path.relative_to(ROOT)): sha(exact_path)}
    bindings.update(zero_scalar(scalar4))
    bindings.update(zero_scalar(scalar5))
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-full-family-audit-v1',
        'passed': True,
        'physical_k5_k6_channels': 285,
        'explicit_image_channels': 275,
        'separately_zero_vector_k5_scalar_channels': 10,
        'target_grade4_keys': 96,
        'target_grade5_keys': 96,
        'mode': exact['mode'],
        'exact_zero_or_exclusion': True,
        'bindings': bindings,
        'boundary': ('Only the complete k5/k6 correction family on these 192 '
                     'selected target coordinates for the fixed lower-order '
                     'representative. No all-selected, full-target, source '
                     'constraint, physical quotient, or irreducibility claim.'),
    }
    out = BASE / 'coupled_vector_320_t4_s2_joint_grade45_full_family_audit_v1.json'
    assert not out.exists()
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'mode': report['mode']}), flush=True)


if __name__ == '__main__':
    main()
