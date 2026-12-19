#!/usr/bin/env python3
"""Deterministic disjoint grade-five holdout for the corrected s3 candidate."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OLD = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_disjoint96_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    defect = json.loads(DEFECT.read_text())
    old = json.loads(OLD.read_text())
    assert defect['passed'] and old['passed']
    excluded = {tuple(row[:3]) for row in old['residual_rows']}
    assert len(excluded) == 96
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    candidates = []
    for row in rows:
        key = tuple(row[:3])
        if (key[2] & 0xffff).bit_count() != 5 or key in excluded:
            continue
        digest = hashlib.sha256(('s3-grade5-holdout-v1:'+
                                 ','.join(map(str, key))).encode()).digest()
        candidates.append((digest, row))
    chosen = [row for _, row in sorted(candidates)[:96]]
    assert len(chosen) == 96
    assert all(tuple(row[:3]) not in excluded for row in chosen)
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-disjoint96-manifest-v1',
        'passed': True,
        'original_nonzero_grade5_candidates': len(candidates),
        'target_keys': len(chosen),
        'disjoint_from_reused96': True,
        'original_defect_rows': chosen,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), DEFECT, OLD, payload)},
        'boundary': ('Deterministic 96-key selected grade-five original-defect '
                     'holdout disjoint from the fit guard. No correction image '
                     'or residual has been evaluated here.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'keys': len(chosen)}), flush=True)


if __name__ == '__main__':
    main()
