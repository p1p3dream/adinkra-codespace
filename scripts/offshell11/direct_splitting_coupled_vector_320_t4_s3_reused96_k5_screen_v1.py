#!/usr/bin/env python3
"""Screen archived k5 images against the s3 residual on the same 96 keys."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank_ops

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s3_grade4_reused96_holdout_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): tuple(row[3:]) for row in rows
            if row[3] or row[4]}


def main():
    assert not OUT.exists()
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and not residual['holdout_zero']
    assert residual['holdout_keys'] == residual['nonzero_holdout_keys'] == 96
    rhs = image(residual['residual_rows'])
    assert len(rhs) == 96
    bindings = {Path(__file__), RESIDUAL, Path(rank_ops.__file__)}
    columns, labels, scales = [], [], []
    coverage = {}
    for branch, expected in (('36', 24), ('84p', 34), ('84n', 34), ('126', 38)):
        seen = set()
        for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s2_grade4_holdout_old_k5_{branch}_*_v2.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['target_keys'] == 96
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                items = json.load(handle)['columns']
            for item in items:
                copy = item['copy']
                assert copy not in seen
                seen.add(copy)
                column = image(item['rows'])
                assert set(column) <= set(rhs)
                columns.append(column)
                labels.append(f'old_k5_{branch}_copy{copy}')
                scales.append(item['integer_source_scale'])
        assert seen == set(range(expected))
        coverage[branch] = expected
    for kind in ('vector9', 'scalar'):
        path = BASE / f'coupled_vector_320_t4_s2_grade4_holdout_{kind}_k5_v2.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['target_keys'] == 96
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            column = image(item['rows'])
            assert set(column) <= set(rhs)
            columns.append(column)
            if kind == 'vector9':
                labels.append(f'vector_k5_vector9_copy{item["copy"]}')
            else:
                labels.append(f'vector_k5_scalar_copy{item["copy"]}_leg{item["null_leg"]}')
            scales.append(item.get('integer_source_scale', 1))
        coverage[kind] = len(items)
    assert len(columns) == len(labels) == len(scales) == 153
    assert len(set(labels)) == 153
    ranks = {}
    independent = None
    for prime in (65521, 65537):
        check = rank_ops.dense_rank(columns, rhs, prime)
        ranks[str(prime)] = {
            'image': check['joint_image_rank'],
            'augmented': check['with_grade4_residual'],
            'components': check['coordinate_components'],
        }
        if independent is None:
            independent = check
    report = {
        'schema': 'coupled-vector-320-t4-s3-reused96-k5-screen-v1',
        'passed': True,
        'target_keys': 96,
        'source_columns': len(columns),
        'nonzero_columns': sum(bool(column) for column in columns),
        'coverage': coverage,
        'ranks': ranks,
        'independent_labels': [labels[index] for index in independent['independent_indices']
                               if index < len(labels)],
        'minor_rows': independent['minor_rows'],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Necessary modular screen of the archived k5 images only '
                     'on 96 reused s3 grade-four holdout rows. The grade-three '
                     'guard, other selected rows, full targets, source constraints '
                     'and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'columns': len(columns)}))


if __name__ == '__main__':
    main()
