#!/usr/bin/env python3
"""Joint selected grade-four/five guard for the recorded k5/k6 inventory."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
PRIOR_ZERO = BASE / 'coupled_vector_320_t4_s3_grade4_full_selected_joint_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade45_full_k56_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source, grade4, grade5, defect, prior = [json.loads(path.read_text())
        for path in (SOURCE, GRADE4, GRADE5, DEFECT, PRIOR_ZERO)]
    assert all(x['passed'] for x in (source, grade4, grade5, defect, prior))
    assert prior['exact_zero']
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    keys5 = {tuple(row[:3]) for row in grade5['residual_rows']}
    assert len(keys4) == len(keys5) == 96 and not keys4 & keys5
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows
                if tuple(row[:3]) in keys5}
    columns, bindings = images.read_columns(source)
    keys = keys4 | keys5
    columns = [{key: value for key, value in column.items() if key in keys}
               for column in columns]
    ranks = {}
    for prime in (65521, 65537):
        result = rank.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [result['joint_image_rank'],
                             result['with_grade4_residual']]
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade45-full-k56-screen-v1',
        'passed': True,
        'grade4_target_keys': len(keys4),
        'grade5_target_keys': len(keys5),
        'physical_source_columns': 285,
        'explicit_source_columns': len(columns),
        'certified_zero_source_columns': 10,
        'ranks_image_augmented': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SOURCE, GRADE4, GRADE5, DEFECT,
                                 PRIOR_ZERO, payload}},
        'boundary': ('Joint necessary screen on 96 selected grade-four and '
                     '96 selected grade-five keys, preserving the earlier '
                     'grade-four closure. Full selected and full-target '
                     'equations, source constraints and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
