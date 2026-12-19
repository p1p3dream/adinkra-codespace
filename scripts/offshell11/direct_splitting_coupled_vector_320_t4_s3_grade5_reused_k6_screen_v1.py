#!/usr/bin/env python3
"""Necessary s3 grade-five screen on reused exact k6 target images."""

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
KEYS = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_reused_k6_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    key_receipt = json.loads(KEYS.read_text())
    defect = json.loads(DEFECT.read_text())
    assert screen['passed'] and key_receipt['passed'] and defect['passed']
    keys = {tuple(row[:3]) for row in key_receipt['residual_rows']}
    assert len(keys) == 96 and all((key[2] & 0xffff).bit_count() == 5 for key in keys)
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows
                if tuple(row[:3]) in keys}
    assert set(baseline) <= keys
    columns, bindings = images.read_columns(screen)
    chosen = [(label, scale, column) for label, scale, column in
              zip(screen['column_labels'], screen['source_scales'], columns)
              if '_k6_' in label]
    assert len(chosen) == 132
    chosen_columns = [{key: value for key, value in column.items() if key in keys}
                      for _, _, column in chosen]
    assert all(set(column) <= keys for column in chosen_columns)
    ranks = {}
    for prime in (65521, 65537):
        result = rank.dense_rank(chosen_columns, baseline, prime)
        ranks[str(prime)] = [result['joint_image_rank'],
                             result['with_grade4_residual']]
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-reused-k6-screen-v1',
        'passed': True,
        'target_keys': len(keys),
        'nonzero_defect_keys_on_target': len(baseline),
        'source_columns': len(chosen),
        'nonzero_source_columns': sum(bool(column) for column in chosen_columns),
        'ranks_image_augmented': ranks,
        'labels': [label for label, _, _ in chosen],
        'source_scales': [scale for _, scale, _ in chosen],
        'target_rows': [list(key) for key in sorted(keys)],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SCREEN, KEYS, DEFECT, payload}},
        'boundary': ('Modular necessary image screen on 96 reused selected '
                     'grade-five target rows. Grade-five correction sources '
                     'have radical degree six. This is not an exact rational '
                     'fit, a full selected replay, or a full target result.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
