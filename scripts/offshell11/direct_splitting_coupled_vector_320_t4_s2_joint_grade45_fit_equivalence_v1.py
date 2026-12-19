#!/usr/bin/env python3
"""Bind the 104-term fit reused by the complete-family screen."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
EARLY = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_8c37e31f20a5_v2_exact_v2.json'
FULL = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
OUT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_fit_equivalence_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    early = json.loads(EARLY.read_text())
    full = json.loads(FULL.read_text())
    assert all(item['passed'] and item['mode'] == 'exact_fit' and item['exact_zero']
               for item in (early, full))
    assert early['source_columns'] == 226 and full['source_columns'] == 275
    assert early['terms'] == full['terms']
    assert early['common_integer_multiplier'] == full['common_integer_multiplier']
    assert len(full['terms']) == 104
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-fit-equivalence-v1',
        'passed': True,
        'early_source_columns': 226,
        'full_source_columns': 275,
        'identical_terms': 104,
        'identical_common_multiplier': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (Path(__file__), EARLY, FULL)},
        'boundary': ('Only coefficient-by-coefficient equality of these two '
                     'guarded exact fits. Does not verify any new target rows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'identical_terms': 104}), flush=True)


if __name__ == '__main__':
    main()
