#!/usr/bin/env python3
"""Joint exact selected grade-zero/one old correction for fixed-null fourth order."""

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
DEFECT = BASE/'coupled_vector_320_t4_s0_grade01_old_full_v1.json'
GRADE0 = BASE/'coupled_vector_320_t4_s0_grade0_old_screen_v1.json'
IMAGES = [BASE/f'coupled_vector_320_t4_s0_old_grade1_image_k{k}_{label}_v1.json'
          for k, labels in ((1, ('36', '84', '126')),
                            (2, ('36', '84')))
          for label in labels]
OUT = BASE/'coupled_vector_320_t4_s0_grade01_joint_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        return receipt, payload, json.load(handle)


def main():
    assert not OUT.exists()
    defect_receipt, defect_payload, defect_data = load(DEFECT)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']
              if sextic.selected(a, alpha, mask)}
    assert len(defect) == 13276
    by_label = {}
    bindings = [DEFECT, defect_payload, Path(__file__)]
    for path in [GRADE0]+IMAGES:
        _, payload, data = load(path)
        for item in data['columns']:
            label = (item['k'], item['branch'], item['copy'])
            column = by_label.setdefault(label, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows)
            column.update(rows)
        bindings.extend((path, payload))
    labels = sorted(x for x in by_label if x[0] in (1, 2))
    columns = [by_label[label] for label in labels]
    assert len(columns) == 51
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_residual': augmented}
        if prime == 65521:
            selected_pivots, independent = pivots, chosen
    assert ranks['65521'] == ranks['65537'] == {'old_image': 16, 'with_residual': 16}
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in independent] for key, component in selected_pivots]
    rhs = [defect.get(key, (0, 0))[component]
           for key, component in selected_pivots]
    coefficients = exact.solve(matrix, rhs)
    result = defaultdict(Fraction)
    for j, coefficient in zip(independent, coefficients):
        if not coefficient:
            continue
        for key, pair in columns[j].items():
            for component, value in enumerate(pair):
                if value:
                    result[key, component] += coefficient*value
    expected = {(key, component): value
                for key, pair in defect.items()
                for component, value in enumerate(pair) if value}
    assert {key: value for key, value in result.items() if value} == expected
    terms = [{'channel': list(labels[j]),
              'coefficient': [value.numerator, value.denominator]}
             for j, value in zip(independent, coefficients) if value]
    assert terms
    report = {'schema': 'coupled-vector-320-t4-s0-grade01-joint-exact-v1',
              'passed': True, 'selected_grade1_residual_keys': len(defect),
              'old_source_columns': len(columns), 'ranks': ranks,
              'solution_terms': terms,
              'exact_selected_grade01_residual_nonzero': 0,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'Joint exact cancellation on sampled grade-zero/one rows after the first correction. Full grade-zero/one replay, grade-two spill, vector channels and complete fourth-order closure remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': 16, 'terms': len(terms)}, sort_keys=True))


if __name__ == '__main__':
    main()
