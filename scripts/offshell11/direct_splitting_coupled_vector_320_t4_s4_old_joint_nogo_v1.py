#!/usr/bin/env python3
"""Exact selected-row obstruction to an old-only theta-ten pure-fourth repair."""

import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from functools import reduce
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s4_selected_defect_compare_v1.json'
MERGED = BASE/'coupled_vector_320_t4_s4_selected_defect_merged_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_old_joint_nogo_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(column, row):
    key, component = row
    return column.get(key, (0, 0))[component]


def image_receipts():
    paths = []
    for label in ('36', '84'):
        paths.append(BASE/f'coupled_vector_320_t4_s4_old_grade7_image_k7_{label}_v1.json')
    paths += sorted(BASE.glob(
        'coupled_vector_320_t4_s4_old_grade7_image_coupled_vector_320_t4_theta10_old_transport_k7_126_*_v1_v2.json'))
    assert len(paths) == 5
    for label in ('36', '84', '126'):
        paths.append(BASE/f'coupled_vector_320_t4_s4_old_grade7_image_k8_{label}_v1.json')
    for k in (8, 9):
        for label in ('36', '84', '126'):
            paths.append(BASE/f'coupled_vector_320_t4_s4_old_grade8_image_k{k}_{label}_v1.json')
    for k in (9, 10):
        for label in ('36', '84', '126'):
            if k == 10 and label == '126':
                continue
            paths.append(BASE/f'coupled_vector_320_t4_s4_old_grade9_image_k{k}_{label}_v1.json')
    return paths


def main():
    assert not OUT.exists()
    comparison = json.loads(DEFECT.read_text())
    merged = json.loads(MERGED.read_text())
    assert comparison['passed'] and merged['passed']
    defect_path = ROOT/merged['payload']
    assert sha(defect_path) == merged['payload_sha256']
    with gzip.open(defect_path, 'rt') as handle:
        defect = {(a, alpha, mask): (re, im)
                  for a, alpha, mask, re, im in json.load(handle)['rows']}
    assert len(defect) == 22794
    labels = {}
    bindings = [DEFECT, MERGED, defect_path, Path(__file__)]
    for receipt_path in image_receipts():
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        payload_path = ROOT/receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            batch = json.load(handle)['columns']
        for item in batch:
            channel = (item['k'], item['branch'], item['copy'])
            target_grade = (next(iter(item['rows']))[2] & 0xffff).bit_count() if item['rows'] else None
            column = labels.setdefault(channel, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows), (channel, target_grade)
            column.update(rows)
        bindings.extend((receipt_path, payload_path))
    source_labels = sorted(labels)
    columns = [labels[key] for key in source_labels]
    assert len(columns) == 142
    assert all((mask & 0xffff).bit_count() in (7, 8, 9)
               for column in columns for _, _, mask in column)
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(columns, prime)
        augmented, augmented_pivots, augmented_chosen = sextic.rank_with_pivots(
            columns+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_defect': augmented}
        if prime == 65521:
            rows, independent = pivots, chosen
            augmented_rows, augmented_independent = augmented_pivots, augmented_chosen
    assert ranks['65521'] == ranks['65537']
    rank = ranks['65521']['old_image']
    assert ranks['65521']['with_defect'] == rank+1
    assert augmented_independent[-1] == len(columns)
    extra = list(set(augmented_rows)-set(rows))
    assert len(extra) == 1
    extra = extra[0]
    matrix_t = [[entry(columns[j], row) for row in rows]
                for j in independent]
    rhs = [entry(columns[j], extra) for j in independent]
    coefficients = exact.solve(matrix_t, rhs)
    weights = {row: -value for row, value in zip(rows, coefficients) if value}
    weights[extra] = Fraction(1)
    assert all(sum(value*entry(column, row) for row, value in weights.items()) == 0
               for column in columns)
    response = sum(value*entry(defect, row) for row, value in weights.items())
    assert response
    denominator = reduce(math.lcm, (value.denominator for value in weights.values()), 1)
    primitive = {row: int(value*denominator) for row, value in weights.items()}
    gcd = reduce(math.gcd, (abs(value) for value in primitive.values()))
    primitive = {row: value//gcd for row, value in primitive.items()}
    if next(iter(sorted(primitive.items())))[1] < 0:
        primitive = {row: -value for row, value in primitive.items()}
    primitive_response = sum(value*entry(defect, row)
                             for row, value in primitive.items())
    assert primitive_response
    report = {'schema': 'coupled-vector-320-t4-s4-old-joint-nogo-v1',
              'passed': True, 'old_theta10_source_channels': len(columns),
              'selected_defect_keys': len(defect),
              'ranks': ranks,
              'exact_dual_rows': [[*key, component, value]
                                  for (key, component), value in sorted(primitive.items())],
              'exact_dual_nonzero_defect_response': primitive_response,
              'exact_dual_zero_on_all_old_columns': True,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Selected-row old-only obstruction for the fixed cubic representative in the pure t4 s4 coefficient. Vector theta-ten sources, alternative lower-order representatives, unselected coordinates, other fourth coefficients, source constraints and irreducibility remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'dual_rows': len(primitive),
                      'defect_response': primitive_response}))


if __name__ == '__main__':
    main()
