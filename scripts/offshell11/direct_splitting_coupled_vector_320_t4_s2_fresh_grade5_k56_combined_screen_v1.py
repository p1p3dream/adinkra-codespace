#!/usr/bin/env python3
"""Incremental exact-row rank screen for available k5 and k6 images."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
AUDIT = BASE / 'coupled_vector_320_theta10_k4_k6_swap_audit_v1.json'
EXPECTED = {'36': 24, '84p': 32, '84n': 32, '126': 30}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)


def image(rows):
    return {tuple(row[:3]): (row[3], row[4]) for row in rows
            if row[3] or row[4]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--complete', action='store_true')
    args = parser.parse_args()
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    baseline = image(residual['residual_rows'])
    assert len(baseline) == 96
    audit = json.loads(AUDIT.read_text())
    assert audit['passed']
    bindings = {Path(__file__), Path(prior.__file__), RESIDUAL, AUDIT}
    labels = []
    columns = []
    scales = []
    coverage = {}
    for branch, expected in EXPECTED.items():
        seen = set()
        paths = sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_*_v2.json'))
        for path in paths:
            receipt, payload = load(path, bindings)
            assert receipt['branch'] == branch and receipt['target_keys'] == 96
            assert len(receipt['copies']) == len(payload['columns'])
            for item in payload['columns']:
                copy = item['copy']
                assert copy in receipt['copies'] and copy not in seen
                seen.add(copy)
                labels.append(f'old_k6_{branch}_copy{copy}')
                columns.append(image(item['rows']))
                scales.append(item['integer_source_scale'])
        assert seen <= set(range(expected))
        if args.complete:
            assert seen == set(range(expected)), (branch, len(seen), expected)
        coverage[branch] = sorted(seen)
    for kind in ('scalar', 'vector9'):
        path = BASE / f'coupled_vector_320_t4_s2_fresh_grade5_vector_k6_{kind}_v2.json'
        receipt, payload = load(path, bindings)
        assert receipt['target_keys'] == 96
        count = 4 if kind == 'scalar' else 10
        assert len(payload['columns']) == count
        for item in payload['columns']:
            label = (f'vector_k6_{kind}_copy{item["copy"]}' +
                     (f'_leg{item["null_leg"]}' if kind == 'scalar' else ''))
            labels.append(label)
            columns.append(image(item['rows']))
            scales.append(item.get('integer_source_scale', 1))
    k5_coverage = {}
    for branch, expected in (('36', 24), ('126', 6)):
        seen = set()
        paths = sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k5_{branch}_*_v2.json'))
        for path in paths:
            receipt, payload = load(path, bindings)
            assert receipt['branch'] == branch and receipt['target_keys'] == 96
            for item in payload['columns']:
                copy = item['copy']
                assert copy in receipt['copies'] and copy not in seen
                seen.add(copy)
                labels.append(f'old_k5_{branch}_copy{copy}')
                columns.append(image(item['rows']))
                scales.append(item['integer_source_scale'])
        assert seen <= set(range(expected))
        if args.complete:
            assert seen == set(range(expected)), (branch, len(seen), expected)
        k5_coverage[branch] = sorted(seen)
    vector_k5 = BASE / 'coupled_vector_320_t4_s2_fresh_grade5_vector_k5_vector9_v1.json'
    if args.complete or vector_k5.exists():
        receipt, payload = load(vector_k5, bindings)
        assert receipt['target_keys'] == 96 and len(payload['columns']) == 13
        for item in payload['columns']:
            labels.append(f'vector_k5_vector9_copy{item["copy"]}')
            columns.append(image(item['rows']))
            scales.append(item['integer_source_scale'])
    ranks = {}
    rank_details = None
    for prime in (65521, 65537):
        detail = prior.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [detail['joint_image_rank'], detail['with_grade4_residual']]
        if prime == 65521:
            rank_details = detail
    signature = ('_'.join(f'{branch}{len(coverage[branch])}' for branch in EXPECTED)
                 + '_' + '_'.join(f'k5{branch}{len(k5_coverage[branch])}'
                                  for branch in ('36', '126'))
                 + f'_k5v{int(vector_k5.exists())}')
    path = BASE / f'coupled_vector_320_t4_s2_fresh_grade5_k56_combined_{signature}_screen_v1.json'
    assert not path.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-k56-combined-screen-v1',
        'passed': True,
        'complete_channel_family': args.complete,
        'coverage': coverage,
        'k5_coverage': k5_coverage,
        'column_labels': labels,
        'source_scales': scales,
        'nonzero_columns': sum(bool(column) for column in columns),
        'ranks_image_augmented': ranks,
        'modular_independent_indices': rank_details['independent_indices'],
        'modular_minor_rows': rank_details['minor_rows'],
        'bindings': {str(item.relative_to(ROOT)): sha(item) for item in bindings},
        'boundary': ('Only the 96 fresh grade-five rows. Modular ranks are lower '
                     'bounds unless supplemented by an exact dependence or dual '
                     'certificate. Lower-grade guards, other selected rows, '
                     'and full-target closure are separate.'),
    }
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'coverage': {key: len(value) for key, value in coverage.items()},
                      'k5_coverage': {key: len(value) for key, value in k5_coverage.items()},
                      'nonzero_columns': report['nonzero_columns'],
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
