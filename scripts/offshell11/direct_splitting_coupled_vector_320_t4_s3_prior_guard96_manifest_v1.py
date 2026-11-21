#!/usr/bin/env python3
"""Select a deterministic 96-row prior grade-four guard for the s3 fit."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIOR = BASE / 'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
HOLDOUT = BASE / 'coupled_vector_320_t4_s3_grade4_reused96_holdout_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_prior_guard96_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    prior = json.loads(PRIOR.read_text())
    holdout = json.loads(HOLDOUT.read_text())
    assert prior['passed'] and holdout['passed'] and holdout['holdout_keys'] == 96
    payload = ROOT / prior['payload']
    assert sha(payload) == prior['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    keys = sorted({tuple(row[:3]) for row in rows
                   if (row[2] & 0xffff).bit_count() == 4})
    assert len(keys) == prior['nonzero_selected_grade4_residual_keys'] == 44529
    selected = [keys[index * len(keys) // 96] for index in range(96)]
    assert len(set(selected)) == 96
    holdout_keys = {tuple(row[:3]) for row in holdout['residual_rows']}
    assert not set(selected) & holdout_keys
    report = {
        'schema': 'coupled-vector-320-t4-s3-prior-guard96-manifest-v1',
        'passed': True,
        'source_keys': len(keys),
        'target_keys': len(selected),
        'keys': [list(key) for key in selected],
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), PRIOR, payload, HOLDOUT)},
        'boundary': ('Deterministic 96-row sample from the archived s1 selected '
                     'grade-four support, disjoint from the reused 96-row s3 '
                     'holdout. No new image or identity claim.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'target_keys': len(selected)}))


if __name__ == '__main__':
    main()
