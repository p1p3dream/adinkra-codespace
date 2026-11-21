#!/usr/bin/env python3
"""Incremental two-grade screen across all available k5/k6 image families."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
GRADE5 = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['target_keys'] == 96
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)['columns']


def image(rows):
    return {tuple(row[:3]): (row[3], row[4]) for row in rows
            if row[3] or row[4]}


def main():
    guard = json.loads(GRADE4.read_text())
    defect = json.loads(GRADE5.read_text())
    assert guard['passed'] and defect['passed']
    keys4 = {tuple(row[:3]) for row in guard['residual_rows']}
    baseline = image(defect['residual_rows'])
    assert len(keys4) == len(baseline) == 96 and not keys4 & set(baseline)
    bindings = {Path(__file__), Path(prior.__file__), GRADE4, GRADE5}
    columns = []
    labels = []
    scales = []
    coverage = {'old_k5': {}, 'old_k6': {}, 'vector_k5': {}, 'vector_k6': {}}
    for branch in ('36', '84p', '84n', '126'):
        tested5 = set()
        for path5 in sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k5_{branch}_*_v2.json')):
            name4 = path5.name.replace('fresh_grade5', 'grade4_holdout')
            path4 = BASE / name4
            if not path4.exists():
                path4 = BASE / name4.replace('_v2.json', '_v1.json')
            if not path4.exists():
                continue
            receipt5, cols5 = load(path5, bindings)
            receipt4, cols4 = load(path4, bindings)
            assert receipt5['branch'] == receipt4['branch'] == branch
            assert receipt5['copies'] == receipt4['copies']
            assert len(cols5) == len(cols4)
            for item5, item4 in zip(cols5, cols4):
                assert item5['copy'] == item4['copy']
                assert item5['integer_source_scale'] == item4['integer_source_scale']
                copy = item5['copy']
                assert copy not in tested5
                tested5.add(copy)
                col4, col5 = image(item4['rows']), image(item5['rows'])
                assert set(col4) <= keys4 and set(col5) <= set(baseline)
                columns.append(col4 | col5)
                labels.append(f'old_k5_{branch}_copy{copy}')
                scales.append(item5['integer_source_scale'])
        coverage['old_k5'][branch] = sorted(tested5)
    for branch in ('36', '84p', '84n', '126'):
        seen = set()
        for path in sorted(BASE.glob(
            f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_*_v2.json')):
            receipt, items = load(path, bindings)
            assert receipt['branch'] == branch
            for item in items:
                copy = item['copy']
                assert copy not in seen
                seen.add(copy)
                col5 = image(item['rows'])
                assert set(col5) <= set(baseline)
                columns.append(col5)
                labels.append(f'old_k6_{branch}_copy{copy}')
                scales.append(item['integer_source_scale'])
        coverage['old_k6'][branch] = sorted(seen)
    path5 = BASE / 'coupled_vector_320_t4_s2_fresh_grade5_vector_k5_vector9_v1.json'
    path4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_vector9_k5_v2.json'
    receipt5, cols5 = load(path5, bindings)
    receipt4, cols4 = load(path4, bindings)
    assert len(cols5) == len(cols4) == 13
    for item5, item4 in zip(cols5, cols4):
        assert item5['copy'] == item4['copy']
        assert item5['integer_source_scale'] == item4['integer_source_scale']
        columns.append(image(item4['rows']) | image(item5['rows']))
        labels.append(f'vector_k5_vector9_copy{item5["copy"]}')
        scales.append(item5['integer_source_scale'])
    coverage['vector_k5']['vector9'] = list(range(13))
    for kind in ('scalar', 'vector9'):
        path = BASE / f'coupled_vector_320_t4_s2_fresh_grade5_vector_k6_{kind}_v2.json'
        _, items = load(path, bindings)
        for item in items:
            columns.append(image(item['rows']))
            label = f'vector_k6_{kind}_copy{item["copy"]}'
            if kind == 'scalar':
                label += f'_leg{item["null_leg"]}'
            labels.append(label)
            scales.append(item.get('integer_source_scale', 1))
        coverage['vector_k6'][kind] = len(items)
    assert len(columns) == len(labels) == len(scales)
    assert len(set(labels)) == len(labels)
    ranks = {}
    first = None
    for prime in (65521, 65537):
        check = prior.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [check['joint_image_rank'], check['with_grade4_residual']]
        if first is None:
            first = check
    signature = hashlib.sha256(json.dumps(labels, separators=(',', ':')).encode()).hexdigest()[:12]
    out = BASE / f'coupled_vector_320_t4_s2_joint_grade45_incremental_{signature}_v2.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-incremental-v2',
        'passed': True,
        'target_grade4_keys': 96,
        'target_grade5_keys': 96,
        'columns': len(columns),
        'nonzero_columns': sum(bool(column) for column in columns),
        'column_labels': labels,
        'source_scales': scales,
        'coverage': coverage,
        'ranks_image_augmented': ranks,
        'modular_independent_indices': first['independent_indices'],
        'modular_minor_rows': first['minor_rows'],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Incremental named-image two-grade screen only. Missing '
                     'old-k5 grade-four images are not counted. The ten vector '
                     'k5 scalar images are omitted and certified zero in separate '
                     'full-position guard receipts. K6 grade-four images vanish '
                     'by source degree. Modular ranks alone do not certify '
                     'characteristic-zero image rank or a solution.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(columns), 'nonzero_columns': report['nonzero_columns'],
                      'coverage': {k: {b: len(v) if isinstance(v, list) else v
                                       for b, v in x.items()}
                                   for k, x in coverage.items()},
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
