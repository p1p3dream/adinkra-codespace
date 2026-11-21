#!/usr/bin/env python3
"""Test the s3 defect against the archived 300-channel selected-image span."""

import argparse
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
RES3 = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
S3 = BASE/'coupled_vector_320_t4_s3_selected_defect_v1.json'
S1_RES4 = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
SCALAR4 = BASE/'coupled_vector_320_t4_s1_k4_scalar_targeted4_v1.json'
SCALAR5 = BASE/'coupled_vector_320_t4_s1_k5_scalar_targeted4_v1.json'
K3_GROUPS = ('36_0_15', '126_0_5', '126_5_10',
             '126_10_15', '126_15_20', '126_20_23')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    report = json.loads(path.read_text())
    assert report['passed']
    payload = ROOT/report['payload']
    assert sha(payload) == report['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return report, json.load(handle)


def dictionary(rows, multiplier=1):
    return {tuple(row[:3]): (row[3]*multiplier, row[4]*multiplier)
            for row in rows if row[3] or row[4]}


def dense_rank(columns, residual, prime):
    coordinates = sorted({(key, part) for column in columns+[residual]
                          for key, pair in column.items()
                          for part in (0, 1) if pair[part]})
    index = {coordinate: i for i, coordinate in enumerate(coordinates)}
    basis, pivots, chosen = [], [], []
    source_rank = None
    for j, column in enumerate(columns+[residual]):
        if j == len(columns):
            source_rank = len(basis)
        vector = np.zeros(len(coordinates), dtype=np.int64)
        for key, pair in column.items():
            for part in (0, 1):
                if pair[part]:
                    vector[index[key, part]] = pair[part] % prime
        for pivot, old in zip(pivots, basis):
            factor = int(vector[pivot])
            if factor:
                vector = (vector-factor*old) % prime
        nonzero = np.flatnonzero(vector)
        if nonzero.size:
            pivot = int(nonzero[0])
            vector = (vector*pow(int(vector[pivot]), -1, prime)) % prime
            slot = int(np.searchsorted(pivots, pivot))
            pivots.insert(slot, pivot)
            basis.insert(slot, vector)
            chosen.append(j)
    return {'joint_image_rank': source_rank, 'with_grade4_residual': len(basis),
            'independent_indices': chosen[:source_rank],
            'minor_rows': [[*coordinates[i][0], coordinates[i][1]] for i in pivots],
            'coordinate_components': len(coordinates)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--partial-old84-only', action='store_true')
    parser.add_argument('--include-old-k3', action='store_true')
    parser.add_argument('--include-old-k2', action='store_true')
    args = parser.parse_args()
    rank_path = BASE/'coupled_vector_320_t4_s1_grade1234_complete_k4_dense_rank_with_vector_k2_300_v1.json'
    rank_report = json.loads(rank_path.read_text())
    assert rank_report['passed'] and rank_report['columns'] == 300
    expected_labels = set(rank_report['labels'])
    bindings = [Path(__file__), Path(sextic.__file__)]
    _, data3 = load(RES3, bindings)
    _, data4 = load(S3, bindings)
    _, old4 = load(S1_RES4, bindings)
    keys3 = {tuple(row[:3]) for row in data3['rows']}
    full_s3_residual = dictionary(data4['rows'])
    assert len(keys3) == 26792 and len(full_s3_residual) == 1027814
    old3 = {}
    for branch in ('36', '84', '126'):
        for path in sorted(BASE.glob(f'coupled_vector_320_t4_s1_grade3_old_k4_{branch}_*_probe_v1.json')):
            _, data = load(path, bindings)
            for col in data['columns']:
                key = (col['branch'], col['copy'])
                assert key not in old3
                old3[key] = dictionary(col['rows'])
    expected_old3 = {(branch, copy) for branch, total in
                     (('36', 24), ('84p', 32), ('84n', 32), ('126', 30))
                         for copy in range(total)}
    if args.partial_old84_only:
        assert {(branch, copy) for branch in ('84p', '84n') for copy in range(32)} <= set(old3)
    else:
        assert set(old3) == expected_old3
    columns, labels = [], []
    support_by_grade = {}
    if args.include_old_k2:
        for branch, total in (('36', 10), ('84p', 13), ('84n', 13), ('126', 10)):
            label = '84' if branch.startswith('84') else branch
            _, data1 = load(BASE/f'coupled_vector_320_t4_s1_grade1_old_k2_{label}_image_v1.json', bindings)
            _, data2 = load(BASE/f'coupled_vector_320_t4_s1_grade2_old_k2_{label}_0_{total}_probe_v1.json', bindings)
            by1 = {(item['branch'], item['copy']): dictionary(item['rows'])
                   for item in data1['columns']}
            by2 = {(item['branch'], item['copy']): dictionary(item['rows'])
                   for item in data2['columns']}
            for copy in range(total):
                image1, image2 = by1[branch, copy], by2[branch, copy]
                assert not set(image1).intersection(image2)
                columns.append(image1 | image2)
                labels.append(f'old_k2_{branch}_copy{copy}')
                support_by_grade[labels[-1]] = [len(image1), len(image2), 0, 0]
        assert len(labels) == 46
        for leg in (0, 1):
            path = BASE/f'coupled_vector_320_t4_s1_vector_k2_scalar_copy0_leg{leg}_grade12_probe_v1.json'
            _, data = load(path, bindings)
            image = dictionary(data['rows'])
            columns.append(image)
            labels.append(f'vector_k2_scalar_leg{leg}')
            support_by_grade[labels[-1]] = [sum((key[2] & 0xffff).bit_count() == 1 for key in image),
                                             sum((key[2] & 0xffff).bit_count() == 2 for key in image), 0, 0]
        for copy in range(4):
            path = BASE/f'coupled_vector_320_t4_s1_vector_k2_vector9_copy{copy}_grade12_probe_v1.json'
            _, data = load(path, bindings)
            image = dictionary(data['rows'])
            columns.append(image)
            labels.append(f'vector_k2_vector9_copy{copy}')
            support_by_grade[labels[-1]] = [sum((key[2] & 0xffff).bit_count() == 1 for key in image),
                                             sum((key[2] & 0xffff).bit_count() == 2 for key in image), 0, 0]
        assert len(labels) == 52
    if args.include_old_k3:
        old_k2_count = len(labels)
        for stem in K3_GROUPS:
            pairs = []
            for grade in (2, 3):
                path = BASE/f'coupled_vector_320_t4_s1_grade{grade}_old_k3_{stem}_probe_v1.json'
                _, data = load(path, bindings)
                pairs.append(data['columns'])
            assert [(item['branch'], item['copy']) for item in pairs[0]] == [
                (item['branch'], item['copy']) for item in pairs[1]]
            for image2, image3 in zip(*pairs):
                assert image2['k'] == image3['k'] == 3
                left, right = dictionary(image2['rows']), dictionary(image3['rows'])
                assert not set(left).intersection(right)
                columns.append(left | right)
                labels.append(f"old_k3_{image2['branch']}_copy{image2['copy']}")
                support_by_grade[labels[-1]] = [0, len(left), len(right), 0]
        assert len(labels) == old_k2_count+38
    old_branches = (('84p', 32), ('84n', 32)) if args.partial_old84_only else (
        ('36', 24), ('84p', 32), ('84n', 32), ('126', 30))
    for branch, total in old_branches:
        for copy in range(total):
            path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            receipt, data = load(path, bindings)
            assert receipt['branch'] == branch and receipt['copy'] == copy
            scale = receipt['integer_source_scale']
            image3 = {key: (scale*pair[0], scale*pair[1])
                      for key, pair in old3[branch, copy].items()}
            image4 = dictionary(data['rows'])
            assert not set(image3).intersection(image4)
            columns.append(image3 | image4)
            labels.append(f'old_k4_{branch}_copy{copy}')
            support_by_grade[labels[-1]] = [0, 0, len(image3), len(image4)]
    scalar4, data = load(SCALAR4, bindings)
    assert scalar4['columns'] == 4
    scalar4_images = {(col['copy'], col['null_leg']): dictionary(col['rows'])
                      for col in data['columns']}
    for copy in range(2):
        for leg in (0, 1):
            path = BASE/f'coupled_vector_320_t4_s1_vector_k4_scalar_copy{copy}_leg{leg}_targeted3_v1.json'
            receipt, data = load(path, bindings)
            assert receipt['integer_source_scale'] == 1
            image3 = dictionary(data['rows'])
            image4 = scalar4_images[copy, leg]
            assert not set(image3).intersection(image4)
            columns.append(image3 | image4)
            labels.append(f'vector_k4_scalar_copy{copy}_leg{leg}')
            support_by_grade[labels[-1]] = [0, 0, len(image3), len(image4)]
    for copy in range(10):
        path3 = BASE/f'coupled_vector_320_t4_s1_vector_k4_vector9_copy{copy}_targeted3_v1.json'
        path4 = BASE/f'coupled_vector_320_t4_s1_vector9_k4_copy{copy}_targeted4_v1.json'
        receipt3, data3 = load(path3, bindings)
        receipt4, data4 = load(path4, bindings)
        assert receipt3['integer_source_scale'] == receipt4['integer_source_scale']
        image3, image4 = dictionary(data3['rows']), dictionary(data4['rows'])
        assert not set(image3).intersection(image4)
        columns.append(image3 | image4)
        labels.append(f'vector_k4_vector9_copy{copy}')
        support_by_grade[labels[-1]] = [0, 0, len(image3), len(image4)]
    k5_paths = sorted(BASE.glob('coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'))
    for path in k5_paths:
        stem = path.stem
        label = stem.replace('coupled_vector_320_t4_s1_k5_old_', 'old_k5_').replace('_targeted4_v1', '')
        if label not in expected_labels:
            continue
        receipt, data = load(path, bindings)
        columns.append(dictionary(data['rows']))
        labels.append(f"old_k5_{receipt['branch']}_copy{receipt['copy']}")
        support_by_grade[labels[-1]] = [0, 0, 0, len(data['rows'])]
    _, data = load(SCALAR5, bindings)
    assert len(data['columns']) == 10
    for col in data['columns']:
        columns.append(dictionary(col['rows']))
        labels.append(f"vector_k5_scalar_copy{col['copy']}_leg{col['null_leg']}")
        support_by_grade[labels[-1]] = [0, 0, 0, len(col['rows'])]
    for copy in range(13):
        path = BASE/f'coupled_vector_320_t4_s1_vector9_k5_copy{copy}_targeted4_v1.json'
        _, data = load(path, bindings)
        columns.append(dictionary(data['rows']))
        labels.append(f'vector_k5_vector9_copy{copy}')
        support_by_grade[labels[-1]] = [0, 0, 0, len(data['rows'])]
    assert len(labels) == len(set(labels))
    assert args.include_old_k2 and args.include_old_k3 and not args.partial_old84_only
    tested_keys = (set().union(*(column.keys() for column in columns)) |
                   keys3 | set(dictionary(old4['rows'])))
    residual = {key: pair for key, pair in full_s3_residual.items()
                if key in tested_keys and (key[2] & 0xffff).bit_count() <= 4}
    tested_by_grade = {grade: sum((key[2] & 0xffff).bit_count() == grade
                                  for key in residual) for grade in range(1, 6)}
    print('S3 PROJECTED', len(residual), tested_by_grade,
          'support', len(tested_keys), flush=True)
    assert rank_report['labels'] == labels
    assert rank_report['ranks']['65521']['joint_image_rank'] == 117
    assert rank_report['ranks']['65521']['with_grade4_residual'] == 117
    assert rank_report['ranks']['65537']['joint_image_rank'] == 117
    assert rank_report['ranks']['65537']['with_grade4_residual'] == 117
    chosen_labels = rank_report['ranks']['65521']['independent_labels']
    pivot_rows = rank_report['ranks']['65521']['minor_rows']
    assert len(chosen_labels) == len(pivot_rows) == 117
    by_label = dict(zip(labels, columns))
    chosen = [by_label[label] for label in chosen_labels]
    matrix = [[col.get(tuple(row[:3]), (0, 0))[row[3]] for col in chosen]
              for row in pivot_rows]
    rhs = [-residual.get(tuple(row[:3]), (0, 0))[row[3]] for row in pivot_rows]
    print('SOLVE', len(matrix), flush=True)
    coefficients = exact.solve(matrix, rhs)
    common = lcm(*(value.denominator for value in coefficients))
    accumulator = defaultdict(lambda: [0, 0])
    for label, column, coefficient in zip(chosen_labels, chosen, coefficients):
        if not coefficient:
            continue
        factor = coefficient.numerator*(common//coefficient.denominator)
        for key, pair in column.items():
            cell = accumulator[key]
            cell[0] += factor*pair[0]
            cell[1] += factor*pair[1]
        print('TERM', label, len(column), flush=True)
    for key, pair in residual.items():
        cell = accumulator[key]
        cell[0] += common*pair[0]
        cell[1] += common*pair[1]
    nonzero = [(key, tuple(pair)) for key, pair in accumulator.items() if any(pair)]
    by_grade = {grade: sum((key[2] & 0xffff).bit_count() == grade for key, _ in nonzero)
                for grade in (1, 2, 3, 4)}
    terms = [{'label': label, 'coefficient': [value.numerator, value.denominator]}
             for label, value in zip(chosen_labels, coefficients) if value]
    out = BASE/'coupled_vector_320_t4_s3_on_s1_channel_screen_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s3-on-s1-channel-screen-v1',
        'passed': True, 'tested_projection_zero': not nonzero,
        'rank_receipt': str(rank_path.relative_to(ROOT)),
        'full_s3_selected_nonzero_rows': len(full_s3_residual),
        'tested_s3_nonzero_rows_by_grade': tested_by_grade,
        'tested_channel_support_keys': len(tested_keys),
        'chosen_columns': len(chosen), 'nonzero_terms': terms,
        'common_integer_multiplier': common,
        'residual_rows_by_grade': by_grade,
        'first_nonzero_rows': [[*key, *pair] for key, pair in nonzero[:5]],
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in bindings+[rank_path, Path(exact.__file__)]},
        'boundary': 'Necessary exact rational screen of the s3 defect only on the existing s1 300-channel selected-image support, grades one through four. It does not test the remaining s3 rows, grades five through seven, new channels, full targets, source constraints, quotient or irreducibility.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'nonzero_terms': len(terms), 'tested_projection_zero': not nonzero,
                      'tested_rows': tested_by_grade, 'residual_rows_by_grade': by_grade,
                      'common_multiplier_bits': common.bit_length()}), flush=True)


if __name__ == '__main__':
    main()
