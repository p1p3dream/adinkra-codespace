#!/usr/bin/env python3
"""Exact old-k2 cancellation of selected t4s1 grade-one rows."""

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
DEFECT = BASE/'coupled_vector_320_t4_s1_selected_defect_v1.json'
IMAGES = [BASE/f'coupled_vector_320_t4_s1_grade1_old_k2_{label}_image_v1.json'
          for label in ('36', '84', '126')]
OUT = BASE/'coupled_vector_320_t4_s1_grade1_old_k2_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        data = json.load(handle)
    return receipt, payload, data


def entries(column):
    return {(key, component): value
            for key, pair in column.items()
            for component, value in enumerate(pair) if value}


def main():
    assert not OUT.exists()
    _, defect_payload, defect_data = load(DEFECT)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']
              if (mask & 0xffff).bit_count() == 1}
    assert len(defect) == 1240
    labels = []
    columns = []
    bindings = [DEFECT, defect_payload, Path(__file__)]
    for path in IMAGES:
        _, payload, data = load(path)
        for item in data['columns']:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, payload))
    assert len(columns) == 46
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_k2_image': rank, 'with_defect': augmented}
        if prime == 65521:
            exact_pivots, exact_independent = pivots, independent
    assert ranks['65521'] == ranks['65537'] == {'old_k2_image': 8, 'with_defect': 8}
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in exact_independent]
              for key, component in exact_pivots]
    rhs = [defect.get(key, (0, 0))[component]
           for key, component in exact_pivots]
    coefficients = exact.solve(matrix, rhs)
    result = defaultdict(Fraction)
    for j, coefficient in zip(exact_independent, coefficients):
        if not coefficient:
            continue
        for key, value in entries(columns[j]).items():
            result[key] += coefficient*value
    expected = entries(defect)
    assert {key: value for key, value in result.items() if value} == expected
    terms = [{'channel': list(labels[j]),
              'coefficient': [value.numerator, value.denominator]}
             for j, value in zip(exact_independent, coefficients) if value]
    report = {'schema': 'coupled-vector-320-t4-s1-grade1-old-k2-exact-v1',
              'passed': True, 'selected_grade1_keys': len(defect),
              'old_k2_columns': len(columns), 'ranks': ranks,
              'solution_terms': terms, 'exact_selected_residual_nonzero': 0,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Selected grade-one cancellation only. Full grade-one replay and all higher grades remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'terms': terms}), flush=True)


if __name__ == '__main__':
    main()
