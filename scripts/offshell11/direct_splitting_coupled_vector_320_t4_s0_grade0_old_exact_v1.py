#!/usr/bin/env python3
"""Exact old-parent representation of the sampled fixed-null grade-zero defect."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SCREEN = BASE/'coupled_vector_320_t4_s0_grade0_old_screen_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s0_defect_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_grade0_old_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    defect_receipt = json.loads(DEFECT.read_text())
    assert screen['passed'] and defect_receipt['passed']
    screen_payload = ROOT/screen['payload']
    defect_payload = ROOT/defect_receipt['payload']
    assert sha(screen_payload) == screen['payload_sha256']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    with gzip.open(screen_payload, 'rt') as handle:
        columns_data = json.load(handle)['columns']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_rows
              if (mask & 0xffff).bit_count() == 0
              and sextic.selected(a, alpha, mask)}
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in item['rows']}
               for item in columns_data]
    rank, pivots, chosen = sextic.rank_with_pivots(columns, 65521)
    assert rank == screen['ranks']['65521']['old_image'] == 3
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in chosen] for key, component in pivots]
    rhs = [defect.get(key, (0, 0))[component] for key, component in pivots]
    coefficients = exact.solve(matrix, rhs)
    result = defaultdict(Fraction)
    for j, coefficient in zip(chosen, coefficients):
        for key, pair in columns[j].items():
            for component, value in enumerate(pair):
                if value:
                    result[key, component] += coefficient*value
    expected = {(key, component): value
                for key, pair in defect.items()
                for component, value in enumerate(pair) if value}
    assert {key: value for key, value in result.items() if value} == expected
    terms = [{'channel': [columns_data[j]['k'], columns_data[j]['branch'],
                          columns_data[j]['copy']],
              'coefficient': [value.numerator, value.denominator]}
             for j, value in zip(chosen, coefficients) if value]
    report = {'schema': 'coupled-vector-320-t4-s0-grade0-old-exact-v1',
              'passed': True, 'selected_grade0_defect_keys': len(defect),
              'old_rank': rank, 'solution_terms': terms,
              'exact_selected_residual_nonzero': 0,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (SCREEN, screen_payload, DEFECT,
                                        defect_payload, Path(__file__))},
              'boundary': 'Exact old-parent representation on 938 sampled grade-zero keys only. Full grade-zero, adjacent grade-one, vector channels and the complete fourth-order lift remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': terms}, sort_keys=True))


if __name__ == '__main__':
    main()
