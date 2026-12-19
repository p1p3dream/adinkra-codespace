#!/usr/bin/env python3
"""Exact selected-row dual for the complete fixed-null old-parent screen."""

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
import direct_splitting_coupled_vector_320_t4_s0_old_joint_screen_v1 as screen
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
SCREEN = BASE/'coupled_vector_320_t4_s0_old_joint_screen_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_old_joint_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(column, row):
    key, component = row
    return column.get(key, (0, 0))[component]


def main():
    assert not OUT.exists()
    screening = json.loads(SCREEN.read_text())
    assert screening['passed']
    assert screening['old_source_channels'] == 142
    assert all(item['with_residual'] == item['old_image']+1
               for item in screening['ranks'].values())
    defect_receipt = json.loads(DEFECT.read_text())
    assert defect_receipt['passed']
    defect_path = ROOT/defect_receipt['payload']
    assert sha(defect_path) == defect_receipt['payload_sha256']
    with gzip.open(defect_path, 'rt') as handle:
        residual = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in residual
              if sextic.selected(a, alpha, mask)}
    by_label = {}
    bindings = [SCREEN, DEFECT, defect_path, Path(__file__)]
    for path in screen.image_receipts():
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            batch = json.load(handle)['columns']
        for item in batch:
            label = (item['k'], item['branch'], item['copy'])
            column = by_label.setdefault(label, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows)
            column.update(rows)
        bindings.extend((path, payload))
    labels = sorted(by_label)
    assert len(labels) == 142
    columns = [by_label[label] for label in labels]
    rank, rows, independent = sextic.rank_with_pivots(columns, 65521)
    augmented, augmented_rows, augmented_independent = sextic.rank_with_pivots(
        columns+[defect], 65521)
    assert augmented == rank+1 and augmented_independent[-1] == len(columns)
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
    report = {'schema': 'coupled-vector-320-t4-s0-old-joint-dual-v1',
              'passed': True, 'old_theta10_source_channels': len(columns),
              'selected_residual_keys': len(defect),
              'ranks': screening['ranks'],
              'exact_dual_rows': [[*key, component, value]
                                  for (key, component), value in sorted(primitive.items())],
              'exact_dual_nonzero_residual_response': primitive_response,
              'exact_dual_zero_on_all_old_columns': True,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Selected-row old-only obstruction for the fixed representative in t4s0, conditional on the complete rank jump. Vector theta-ten sources, changed lower representatives, unselected coordinates, other fourth coefficients, and off-shell gates remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': screening['ranks'], 'dual_rows': len(primitive),
                      'residual_response': primitive_response}), flush=True)


if __name__ == '__main__':
    main()
