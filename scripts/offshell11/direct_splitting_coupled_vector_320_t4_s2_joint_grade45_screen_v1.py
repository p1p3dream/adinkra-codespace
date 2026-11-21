#!/usr/bin/env python3
"""Joint grade-four guard and grade-five correction rank screen."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_k56_exact_gate_v1 as gate
import direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_fit_grade4_guard_v1 as guard
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def grade4_images(labels, scales, bindings):
    wanted = {label for label in labels if label.startswith(('old_k5_', 'vector_k5_'))}
    images = {}
    stem = 'coupled_vector_320_t4_s2_grade4_holdout_old_k5_'
    for branch, groups in (
        ('36', ((0, 1), (1, 4), (4, 8), (8, 12), (12, 16),
                (16, 20), (20, 24))),
        ('126', ((0, 1), (1, 3), (3, 6))),
    ):
        for start, stop in groups:
            path = BASE / f'{stem}{branch}_{start}_{stop}_v1.json'
            for item in guard.load(path, bindings):
                label = f'old_k5_{branch}_copy{item["copy"]}'
                if label in wanted:
                    assert label not in images
                    images[label] = item
    path = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_vector9_k5_v1.json'
    for item in guard.load(path, bindings):
        label = f'vector_k5_vector9_copy{item["copy"]}'
        if label in wanted:
            assert label not in images
            images[label] = item
    assert set(images) == wanted
    for label, scale in zip(labels, scales):
        if label in images:
            assert images[label]['integer_source_scale'] == scale
    return {label: gate.image(item['rows']) for label, item in images.items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('screen', type=Path)
    args = parser.parse_args()
    source_path = args.screen if args.screen.is_absolute() else ROOT / args.screen
    source = json.loads(source_path.read_text())
    assert source['passed'] and source['schema'] == (
        'coupled-vector-320-t4-s2-fresh-grade5-k56-combined-screen-v1')
    columns5, bindings = gate.load_images(source)
    bindings.update((Path(__file__), Path(gate.__file__), Path(guard.__file__),
                     Path(prior.__file__), source_path, gate.RESIDUAL, guard.GRADE4))
    columns4 = grade4_images(source['column_labels'], source['source_scales'], bindings)
    grade4 = json.loads(guard.GRADE4.read_text())
    keys4 = {tuple(row[:3]) for row in grade4['residual_rows']}
    assert len(keys4) == 96
    assert all(set(column) <= keys4 for column in columns4.values())
    residual = json.loads(gate.RESIDUAL.read_text())
    baseline = gate.image(residual['residual_rows'])
    assert len(baseline) == 96 and not set(baseline) & keys4
    columns = []
    for label, column5 in zip(source['column_labels'], columns5):
        column4 = columns4.get(label, {})
        assert not set(column4) & set(column5)
        columns.append(column4 | column5)
    ranks = {}
    for prime in (65521, 65537):
        check = prior.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [check['joint_image_rank'], check['with_grade4_residual']]
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-screen-v1',
        'passed': True,
        'source_screen': str(source_path.relative_to(ROOT)),
        'columns': len(columns),
        'grade4_guard_keys': 96,
        'grade5_residual_keys': 96,
        'nonzero_grade4_columns': sum(bool(columns4.get(label))
                                      for label in source['column_labels']),
        'ranks_image_augmented': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Only the 96 prior grade-four holdout rows plus 96 fresh '
                     'grade-five rows, with the source columns in the named '
                     'partial screen. K6 radical degree six cannot reach grade '
                     'four by one derivative. Original larger guards, other '
                     'selected rows and full target remain open.'),
    }
    out = BASE / f'{source_path.stem}_joint_grade45_v1.json'
    assert not out.exists()
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'ranks': ranks, 'nonzero_grade4_columns': report['nonzero_grade4_columns']}),
          flush=True)


if __name__ == '__main__':
    main()
