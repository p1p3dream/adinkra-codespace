#!/usr/bin/env python3
"""Four-grade necessary rank including all six vector-parent k2 channels."""

import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
RES3 = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
RES4 = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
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
    bindings = [Path(__file__), Path(sextic.__file__)]
    _, data3 = load(RES3, bindings)
    _, data4 = load(RES4, bindings)
    keys3 = {tuple(row[:3]) for row in data3['rows']}
    residual = dictionary(data4['rows'])
    assert len(keys3) == 26792 and len(residual) == 44529
    assert not keys3.intersection(residual)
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
    ranks = {}
    for prime in (65521, 65537):
        result = dense_rank(columns, residual, prime)
        result['independent_labels'] = [labels[j] for j in result.pop('independent_indices')]
        ranks[str(prime)] = result
        print(prime, result['joint_image_rank'], result['with_grade4_residual'], flush=True)
    if args.include_old_k2 and args.include_old_k3:
        stem = ('grade1234_old84_vector_partial_dense_rank_with_vector_k2' if args.partial_old84_only
                else 'grade1234_complete_k4_dense_rank_with_vector_k2')
    elif args.include_old_k3:
        stem = ('grade234_old84_vector_partial_rank' if args.partial_old84_only
                else 'grade234_complete_k4_joint_rank')
    else:
        stem = ('grade34_old84_vector_partial_rank' if args.partial_old84_only
                else 'grade34_complete_k4_joint_rank')
    out = BASE/f'coupled_vector_320_t4_s1_{stem}_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': f'coupled-vector-320-t4-s1-{stem.replace("_", "-")}-v1',
        'passed': True, 'columns': len(labels), 'old_k2_columns': 46 if args.include_old_k2 else 0,
        'vector_k2_columns': 6 if args.include_old_k2 else 0,
        'old_k3_columns': 38 if args.include_old_k3 else 0,
        'old_k4_columns': sum(total for _, total in old_branches),
        'vector_k4_columns': 14, 'old_k5_columns': len(k5_paths),
        'vector_k5_columns': 23, 'grade3_guard_rows': len(keys3),
        'grade4_residual_rows': len(residual), 'labels': labels,
        'support_by_grade': support_by_grade, 'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Necessary joint rank on originally nonzero sampled grade-three and grade-four rows'
                     + (' plus the originally nonzero sampled grade-two rows' if args.include_old_k3 else '')
                     + (' and grade-one rows.' if args.include_old_k2 else '.') + ' '
                     + ('Only old 84 k4 channels are included; old 36/126 k4 channels remain excluded from this preliminary screen. '
                        if args.partial_old84_only else 'All old and vector k4 channels are included. ')
                     + 'Old k5 coverage is partial until all 130 copies finish. Old k3 84 and vector k3 zero-image audits are separate. Initially zero rows, full target, source constraints and irreducibility remain open. Modular rank alone is not a characteristic-zero exclusion certificate.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(labels), 'ranks': {p: [r['joint_image_rank'], r['with_grade4_residual']]
                                                      for p, r in ranks.items()}}), flush=True)


if __name__ == '__main__':
    main()
