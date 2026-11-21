#!/usr/bin/env python3
"""Exact two-grade dual for a bounded fourth-order correction family."""

import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_k56_exact_gate_v1 as gate
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_screen_v1 as joint
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('screen', type=Path)
    args = parser.parse_args()
    path = args.screen if args.screen.is_absolute() else ROOT / args.screen
    screen = json.loads(path.read_text())
    assert screen['passed'] and screen['schema'] == (
        'coupled-vector-320-t4-s2-joint-grade45-screen-v1')
    assert screen['ranks_image_augmented']['65521'] == screen['ranks_image_augmented']['65537']
    rank, augmented = screen['ranks_image_augmented']['65521']
    assert augmented == rank + 1
    source_path = ROOT / screen['source_screen']
    source = json.loads(source_path.read_text())
    grade5, bindings = gate.load_images(source)
    bindings.update((Path(__file__), Path(gate.__file__), Path(joint.__file__),
                     Path(prior.__file__), Path(prior.exact.__file__),
                     path, source_path, gate.RESIDUAL, joint.guard.GRADE4))
    grade4 = joint.grade4_images(source['column_labels'],
                                  source['source_scales'], bindings)
    columns = [grade4.get(label, {}) | column
               for label, column in zip(source['column_labels'], grade5)]
    residual = json.loads(gate.RESIDUAL.read_text())
    baseline = gate.image(residual['residual_rows'])
    check = prior.dense_rank(columns, baseline, 65521)
    assert [check['joint_image_rank'], check['with_grade4_residual']] == [rank, augmented]
    indices = check['independent_indices']
    rows = check['minor_rows']
    assert len(indices) == rank and len(rows) == rank + 1
    chosen = [columns[index] for index in indices]
    matrix = [[gate.at(column, row) for column in chosen] for row in rows]
    selected = gate.independent_rows(matrix, 65521)
    assert len(selected) == rank
    extra = next(i for i in range(len(rows)) if i not in set(selected))
    transpose = [[matrix[i][j] for i in selected] for j in range(rank)]
    rhs = [-matrix[extra][j] for j in range(rank)]
    left = prior.exact.solve(transpose, rhs)
    dual = [Fraction(0)]*len(rows)
    for i, value in zip(selected, left):
        dual[i] = value
    dual[extra] = Fraction(1)
    weights = gate.primitive(dual)
    image_values = [sum(weight*gate.at(column, row)
                        for weight, row in zip(weights, rows))
                    for column in columns]
    reading = sum(weight*gate.at(baseline, row)
                  for weight, row in zip(weights, rows))
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-exact-dual-v1',
        'passed': True,
        'screen': str(path.relative_to(ROOT)),
        'source_columns': len(columns),
        'image_rank_modular': rank,
        'augmented_rank_modular': augmented,
        'dual_rows': [[*row, weight] for row, weight in zip(rows, weights) if weight],
        'nonzero_column_readings': sum(value != 0 for value in image_values),
        'defect_reading': reading,
        'exact_exclusion': all(value == 0 for value in image_values) and reading != 0,
        'bindings': {str(item.relative_to(ROOT)): sha(item) for item in bindings},
        'boundary': ('Only the named partial k5/k6 family on 96 grade-four guard '
                     'and 96 grade-five residual coordinates. Other source '
                     'channels, the original larger guard, full selected image '
                     'and full target remain open.'),
    }
    out = BASE / f'{path.stem}_exact_dual_v1.json'
    assert not out.exists()
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'exact_exclusion': report['exact_exclusion'],
                      'nonzero_column_readings': report['nonzero_column_readings']}),
          flush=True)


if __name__ == '__main__':
    main()
