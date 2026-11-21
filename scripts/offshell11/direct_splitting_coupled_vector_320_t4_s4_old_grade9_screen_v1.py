#!/usr/bin/env python3
"""Exact old-parent cancellation of the selected grade-nine spill."""

import gzip
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SPILL = BASE/'coupled_vector_320_t4_s4_grade9_spill_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_old_grade9_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    spill = json.loads(SPILL.read_text())
    assert spill['passed']
    spill_payload = ROOT/spill['payload']
    assert sha(spill_payload) == spill['payload_sha256']
    with gzip.open(spill_payload, 'rt') as handle:
        defect = {(a, alpha, mask): (re, im)
                  for a, alpha, mask, re, im in json.load(handle)['rows']}
    columns = []
    labels = []
    bindings = [SPILL, spill_payload, Path(__file__)]
    for k in (9, 10):
        for label in ('36', '84', '126'):
            if k == 10 and label == '126':
                continue
            receipt_path = BASE/f'coupled_vector_320_t4_s4_old_grade9_image_k{k}_{label}_v1.json'
            receipt = json.loads(receipt_path.read_text())
            assert receipt['passed']
            payload_path = ROOT/receipt['payload']
            assert sha(payload_path) == receipt['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                items = json.load(handle)['columns']
            for item in items:
                labels.append((item['k'], item['branch'], item['copy']))
                columns.append({(a, alpha, mask): (re, im)
                                for a, alpha, mask, re, im in item['rows']})
            bindings.extend((receipt_path, payload_path))
    assert len(columns) == len(labels) == 18
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_spill': augmented}
        if prime == 65521:
            rows, independent = pivots, chosen
    assert all(x == {'old_image': 3, 'with_spill': 3} for x in ranks.values())
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in independent] for key, component in rows]
    rhs = [-defect.get(key, (0, 0))[component] for key, component in rows]
    solution = exact.solve(matrix, rhs)
    support = set(defect)
    for j, value in zip(independent, solution):
        if value:
            support.update(columns[j])
    residual = []
    for key in support:
        for component in (0, 1):
            value = Fraction(defect.get(key, (0, 0))[component])
            value += sum(factor*columns[j].get(key, (0, 0))[component]
                         for j, factor in zip(independent, solution) if factor)
            if value:
                residual.append((key, component, value))
                if len(residual) >= 5:
                    break
        if len(residual) >= 5:
            break
    assert not residual, residual
    terms = [[j, *labels[j], value.numerator, value.denominator]
             for j, value in zip(independent, solution) if value]
    report = {'schema': 'coupled-vector-320-t4-s4-old-grade9-screen-v1',
              'passed': True, 'selected_spill_keys': len(defect),
              'old_source_channels': len(columns), 'ranks': ranks,
              'exact_solution_terms': terms,
              'exact_selected_residual_zero': True,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Exact cancellation only on the selected grade-nine spill keys for the fixed grade-eight correction. New terms can disturb grade eight or spill into grade ten; no joint or full fourth-order lift is claimed.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'terms': terms}))


if __name__ == '__main__':
    main()
