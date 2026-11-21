#!/usr/bin/env python3
"""Exact selected grade-eight screen for all old theta-ten correction channels."""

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
OUT = BASE/'coupled_vector_320_t4_s4_old_grade8_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(column, row):
    key, component = row
    return column.get(key, (0, 0))[component]


def main():
    assert not OUT.exists()
    comparison = json.loads(DEFECT.read_text())
    defect_receipt = json.loads(MERGED.read_text())
    assert comparison['passed'] and defect_receipt['passed']
    defect_path = ROOT/defect_receipt['payload']
    assert sha(defect_path) == defect_receipt['payload_sha256']
    with gzip.open(defect_path, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_rows
              if (mask & 0xffff).bit_count() == 8}
    assert len(defect) == comparison['selected_nonzero_by_radical_grade']['8']
    columns = []
    labels = []
    bindings = [DEFECT, MERGED, defect_path, Path(__file__)]
    for k in (8, 9):
        for label in ('36', '84', '126'):
            receipt_path = BASE/f'coupled_vector_320_t4_s4_old_grade8_image_k{k}_{label}_v1.json'
            receipt = json.loads(receipt_path.read_text())
            assert receipt['passed'] and receipt['radical_degree'] == k
            assert receipt['external_type'] == label
            payload_path = ROOT/receipt['payload']
            assert sha(payload_path) == receipt['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                batch = json.load(handle)['columns']
            for item in batch:
                key = (item['k'], item['branch'], item['copy'])
                assert key not in labels
                labels.append(key)
                columns.append({(a, alpha, mask): (re, im)
                                for a, alpha, mask, re, im in item['rows']})
            bindings.extend((receipt_path, payload_path))
    assert len(columns) == len(labels) == 61
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(columns, prime)
        aug_rank, aug_pivots, aug_chosen = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_defect': aug_rank}
        if prime == 65521:
            rows, independent = pivots, chosen
            augmented_rows, augmented_independent = aug_pivots, aug_chosen
    rank = ranks['65521']['old_image']
    assert all(x['old_image'] == rank for x in ranks.values())
    assert all(x['with_defect'] == ranks['65521']['with_defect'] for x in ranks.values())
    report = {'schema': 'coupled-vector-320-t4-s4-old-grade8-screen-v1',
              'passed': True, 'selected_grade8_defect_keys': len(defect),
              'old_source_channels': len(columns), 'source_labels': labels,
              'ranks': ranks,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Only selected grade-eight rows of the pure t4 s4 defect for the fixed cubic representative. Vector theta-ten sources, other target grades, all four mixed fourth coefficients, source constraints and physical quotient remain open.'}
    if ranks['65521']['with_defect'] == rank+1:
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
        first_weight = next(iter(sorted(primitive.items())))[1]
        if first_weight < 0:
            primitive = {row: -value for row, value in primitive.items()}
        primitive_response = sum(value*entry(defect, row)
                                 for row, value in primitive.items())
        assert primitive_response
        report['outcome'] = 'old-parent-selected-grade8-obstruction'
        report['exact_dual_rows'] = [[*key, component, value]
                                     for (key, component), value in sorted(primitive.items())]
        report['exact_dual_nonzero_defect_response'] = primitive_response
        report['exact_dual_zero_on_all_old_columns'] = True
    elif ranks['65521']['with_defect'] == rank:
        matrix = [[entry(columns[j], row) for j in independent] for row in rows]
        rhs = [-entry(defect, row) for row in rows]
        solution = exact.solve(matrix, rhs)
        support = set(defect)
        for j, value in zip(independent, solution):
            if value:
                support.update(columns[j])
        bad = []
        for key in support:
            for component in (0, 1):
                residual = Fraction(defect.get(key, (0, 0))[component])
                residual += sum(value*columns[j].get(key, (0, 0))[component]
                                for j, value in zip(independent, solution) if value)
                if residual:
                    bad.append([*key, component, residual.numerator, residual.denominator])
                    break
            if len(bad) >= 8:
                break
        assert not bad, bad
        report['outcome'] = 'old-parent-selected-grade8-solution'
        report['exact_solution_terms'] = [[j, *labels[j], value.numerator, value.denominator]
                                          for j, value in zip(independent, solution) if value]
        report['exact_selected_residual_zero'] = True
    else:
        raise AssertionError(ranks)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'outcome': report['outcome'],
                      'dual_rows': len(report.get('exact_dual_rows', [])),
                      'solution_terms': len(report.get('exact_solution_terms', []))}))


if __name__ == '__main__':
    main()
