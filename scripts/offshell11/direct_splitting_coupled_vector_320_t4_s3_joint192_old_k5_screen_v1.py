#!/usr/bin/env python3
"""Joint 96-row prior guard and 96-row new residual screen for old k5."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank_ops

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
GUARD = BASE / 'coupled_vector_320_t4_s3_prior_guard96_manifest_v1.json'
RESIDUAL = BASE / 'coupled_vector_320_t4_s3_grade4_reused96_holdout_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_joint192_old_k5_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): tuple(row[3:]) for row in rows
            if row[3] or row[4]}


def load_group(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['target_keys'] == 96
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)['columns']


def main():
    assert not OUT.exists()
    guard = json.loads(GUARD.read_text())
    residual = json.loads(RESIDUAL.read_text())
    assert guard['passed'] and guard['target_keys'] == 96
    assert residual['passed'] and residual['nonzero_holdout_keys'] == 96
    keys_guard = {tuple(key) for key in guard['keys']}
    rhs = image(residual['residual_rows'])
    assert len(keys_guard) == len(rhs) == 96
    assert not keys_guard & set(rhs)
    bindings = {Path(__file__), GUARD, RESIDUAL, Path(rank_ops.__file__)}
    columns, labels, scales = [], [], []
    coverage = {}
    for branch, expected in (('36', 24), ('126', 38)):
        holdout = {}
        prior = {}
        for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s2_grade4_holdout_old_k5_{branch}_*_v2.json')):
            receipt, items = load_group(path, bindings)
            assert receipt['branch'] == branch
            for item in items:
                copy = item['copy']
                assert copy not in holdout
                holdout[copy] = (item['integer_source_scale'], image(item['rows']))
        for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s3_prior_guard96_old_k5_{branch}_*_v1.json')):
            receipt, items = load_group(path, bindings)
            assert receipt['branch'] == branch
            for item in items:
                copy = item['copy']
                assert copy not in prior
                prior[copy] = (item['integer_source_scale'], image(item['rows']))
        assert set(holdout) == set(prior) == set(range(expected))
        for copy in range(expected):
            left_scale, left = holdout[copy]
            right_scale, right = prior[copy]
            assert left_scale == right_scale
            assert set(left) <= set(rhs) and set(right) <= keys_guard
            columns.append(left | right)
            labels.append(f'old_k5_{branch}_copy{copy}')
            scales.append(left_scale)
        coverage[branch] = expected
    assert len(columns) == len(labels) == len(scales) == 62
    ranks = {}
    chosen = None
    for prime in (65521, 65537):
        check = rank_ops.dense_rank(columns, rhs, prime)
        ranks[str(prime)] = {
            'image': check['joint_image_rank'],
            'augmented': check['with_grade4_residual'],
            'components': check['coordinate_components'],
        }
        if chosen is None:
            chosen = check
    report = {
        'schema': 'coupled-vector-320-t4-s3-joint192-old-k5-screen-v1',
        'passed': True,
        'guard_keys': len(keys_guard),
        'residual_keys': len(rhs),
        'source_columns': len(columns),
        'nonzero_columns': sum(bool(column) for column in columns),
        'coverage': coverage,
        'ranks': ranks,
        'independent_labels': [labels[index] for index in chosen['independent_indices']
                               if index < len(labels)],
        'minor_rows': chosen['minor_rows'],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Necessary modular screen on 96 prior-guard and 96 new '
                     's3 grade-four target keys for the 62 old k5 36/126 '
                     'columns only. Other k5 channels, complete selected and '
                     'full targets, source constraints and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'columns': len(columns)}))


if __name__ == '__main__':
    main()
