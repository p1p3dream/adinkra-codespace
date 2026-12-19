#!/usr/bin/env python3
"""Necessary grade-five screen with the complete recorded k5/k6 inventory."""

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
SCREEN = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
FAMILY = BASE / 'coupled_vector_320_t4_s2_joint_grade45_full_family_audit_v1.json'
KEYS = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_full_k56_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    family = json.loads(FAMILY.read_text())
    key_receipt = json.loads(KEYS.read_text())
    defect = json.loads(DEFECT.read_text())
    assert all(x['passed'] for x in (screen, family, key_receipt, defect))
    assert family['explicit_image_channels'] == 275
    assert family['separately_zero_vector_k5_scalar_channels'] == 10
    assert family['physical_k5_k6_channels'] == 285
    keys = {tuple(row[:3]) for row in key_receipt['residual_rows']}
    assert len(keys) == 96
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows
                if tuple(row[:3]) in keys}
    columns, bindings = images.read_columns(screen)
    assert len(columns) == len(screen['column_labels']) == 275
    chosen = [{key: value for key, value in column.items() if key in keys}
              for column in columns]
    ranks = {}
    for prime in (65521, 65537):
        result = rank.dense_rank(chosen, baseline, prime)
        ranks[str(prime)] = [result['joint_image_rank'],
                             result['with_grade4_residual']]
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-full-k56-screen-v1',
        'passed': True,
        'target_keys': len(keys),
        'nonzero_defect_keys_on_target': len(baseline),
        'explicit_source_columns': len(chosen),
        'certified_zero_source_columns': 10,
        'physical_source_columns': 285,
        'nonzero_source_columns': sum(bool(column) for column in chosen),
        'ranks_image_augmented': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SCREEN, FAMILY, KEYS, DEFECT,
                                 payload}},
        'boundary': ('Complete recorded k5/k6 physical family on 96 reused '
                     'selected grade-five rows only. A rank equality is a '
                     'necessary local fit, not full selected or full-target '
                     'closure or an irreducibility result.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
