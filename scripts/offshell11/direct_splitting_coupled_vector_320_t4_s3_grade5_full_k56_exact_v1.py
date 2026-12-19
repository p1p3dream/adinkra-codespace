#!/usr/bin/env python3
"""Exact 96-key grade-five fit using the complete recorded k5/k6 images."""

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
SOURCE = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json'
KEYS = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s3_selected_defect_v1.json'
SCREEN = BASE / 'coupled_vector_320_t4_s3_grade5_full_k56_screen_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_grade5_full_k56_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def at(column, row):
    return column.get(tuple(row[:3]), (0, 0))[row[3]]


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    key_receipt = json.loads(KEYS.read_text())
    defect = json.loads(DEFECT.read_text())
    screen = json.loads(SCREEN.read_text())
    assert all(x['passed'] for x in (source, key_receipt, defect, screen))
    assert screen['ranks_image_augmented'] == {
        '65521': [67, 67], '65537': [67, 67]}
    keys = {tuple(row[:3]) for row in key_receipt['residual_rows']}
    assert len(keys) == 96
    payload = ROOT / defect['payload']
    assert sha(payload) == defect['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows
                if tuple(row[:3]) in keys}
    columns, bindings = images.read_columns(source)
    columns = [{key: value for key, value in column.items() if key in keys}
               for column in columns]
    modular = rank.dense_rank(columns, baseline, 65521)
    selected = modular['independent_indices']
    rows = modular['minor_rows']
    assert len(selected) == len(rows) == 67
    matrix = [[at(columns[j], row) for j in selected] for row in rows]
    coefficients = exact.solve(matrix, [-at(baseline, row) for row in rows])
    nonzero = []
    for key in sorted(keys):
        for part in (0, 1):
            value = Fraction(baseline.get(key, (0, 0))[part])
            value += sum(coefficient*column.get(key, (0, 0))[part]
                         for coefficient, column in
                         zip(coefficients, (columns[j] for j in selected)))
            if value:
                nonzero.append([*key, part, value.numerator, value.denominator])
    assert not nonzero, nonzero[:3]
    terms = [{'label': source['column_labels'][j],
              'source_scale': source['source_scales'][j],
              'coefficient': [c.numerator, c.denominator]}
             for j, c in zip(selected, coefficients) if c]
    report = {
        'schema': 'coupled-vector-320-t4-s3-grade5-full-k56-exact-v1',
        'passed': True,
        'target_keys': len(keys),
        'source_columns': len(columns),
        'characteristic_zero_fit': True,
        'exact_zero_on_96_keys': True,
        'selected_basis_columns': selected,
        'terms': terms,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     bindings | {Path(__file__), SOURCE, KEYS, DEFECT, payload,
                                 SCREEN, Path(images.__file__), Path(rank.__file__),
                                 Path(exact.__file__)}},
        'boundary': ('Exact fit on 96 reused selected grade-five target keys '
                     'using the complete recorded k5/k6 images. This does '
                     'not test other selected or full-target rows, nor the '
                     'grade-four effect of k5 terms.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'exact_zero': True}), flush=True)


if __name__ == '__main__':
    main()
