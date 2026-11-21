#!/usr/bin/env python3
"""Exact 50-row separator for the reused s3 grade-five k6 image screen."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_exact_v2 as images
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as rank
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SCREEN = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
KEYS = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
MODULAR = BASE / 'coupled_vector_320_t4_s3_grade5_reused_k6_screen_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_k6_exact_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at(column, coordinate):
    return column.get(tuple(coordinate[:3]), (0, 0))[coordinate[3]]


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    key_receipt = json.loads(KEYS.read_text())
    defect = json.loads(DEFECT.read_text())
    modular = json.loads(MODULAR.read_text())
    assert all(x['passed'] for x in (screen, key_receipt, defect, modular))
    assert modular['ranks_image_augmented'] == {
        '65521': [49, 50], '65537': [49, 50]}
    keys = {tuple(row[:3]) for row in key_receipt['residual_rows']}
    assert len(keys) == 96
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows
                if tuple(row[:3]) in keys}
    columns, bindings = images.read_columns(screen)
    chosen = [(label, column) for label, column in zip(screen['column_labels'], columns)
              if '_k6_' in label]
    assert len(chosen) == 132
    cols = [{key: value for key, value in column.items() if key in keys}
            for _, column in chosen]
    source = rank.dense_rank(cols, {}, 65521)
    augmented = rank.dense_rank(cols, baseline, 65521)
    assert source['joint_image_rank'] == 49
    assert len(source['minor_rows']) == 49
    assert augmented['with_grade4_residual'] == 50
    source_rows = [tuple(row) for row in source['minor_rows']]
    extra = set(map(tuple, augmented['minor_rows'])) - set(source_rows)
    assert len(extra) == 1
    extra_row = extra.pop()
    selected = source['independent_indices']
    assert len(selected) == 49
    matrix = [[at(cols[j], row) for row in source_rows] for j in selected]
    rhs = [-at(cols[j], extra_row) for j in selected]
    coefficients = exact.solve(matrix, rhs)
    rows = source_rows + [extra_row]
    weights = coefficients + [Fraction(1)]
    for column in cols:
        assert sum(weight*at(column, row)
                   for weight, row in zip(weights, rows)) == 0
    value = sum(weight*at(baseline, row)
                for weight, row in zip(weights, rows))
    assert value
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-k6-exact-dual-v1',
        'passed': True,
        'target_keys': 96,
        'source_columns': len(cols),
        'characteristic_zero_50row_source_rank': 49,
        'characteristic_zero_50row_augmented_rank': 50,
        'selected_column_indices': selected,
        'functional_rows': [list(row) for row in rows],
        'functional_coefficients': [[x.numerator, x.denominator] for x in weights],
        'functional_on_every_source_column_zero': True,
        'functional_on_defect': [value.numerator, value.denominator],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SCREEN, KEYS, DEFECT, payload,
                                 MODULAR, Path(exact.__file__), Path(rank.__file__),
                                 Path(images.__file__)}},
        'boundary': ('Exact obstruction for the 132 named k6 images on the '
                     '96 reused selected grade-five rows. It excludes this '
                     'fixed candidate with that tested correction family, not '
                     'other k5 choices, other parents, or irreducibility.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'source_rank_on_50_rows': 49,
                      'augmented_rank_on_50_rows': 50,
                      'defect_value_nonzero': True}), flush=True)


if __name__ == '__main__':
    main()
