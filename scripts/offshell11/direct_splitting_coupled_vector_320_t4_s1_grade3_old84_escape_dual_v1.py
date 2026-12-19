#!/usr/bin/env python3
"""Second exact dual after allowing the full-grade-two k3 escape direction."""

import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
ESCAPE = BASE/'coupled_vector_320_t4_s1_grade3_k3_escape_selected_v1.json'
FULL = BASE/'coupled_vector_320_t4_s1_grade2_k3_dual_escape_full_v1.json'
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28), (28, 32))
OUT = BASE/'coupled_vector_320_t4_s1_grade3_old84_escape_dual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)


def dictionary(rows):
    return {(a, alpha, mask): (re, im) for a, alpha, mask, re, im in rows}


def main():
    assert not OUT.exists()
    full = json.loads(FULL.read_text())
    assert full['passed'] and full['full_grade2_image_zero']
    bindings = [FULL, Path(__file__), Path(exact.__file__), Path(sextic.__file__)]
    _, defect_data = load(DEFECT, bindings)
    _, escape_data = load(ESCAPE, bindings)
    defect = dictionary(defect_data['rows'])
    escape = dictionary(escape_data['rows'])
    assert len(defect) == 26792 and len(escape) == 26746
    columns = []
    for start, stop in GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_84_{start}_{stop}_probe_v1.json'
        receipt, data = load(path, bindings)
        assert receipt['copies'] == list(range(start, stop))
        columns.extend(dictionary(item['rows']) for item in data['columns'])
    assert len(columns) == 64
    ranks = {}
    for prime in (65521, 65537):
        first, _, _ = sextic.rank_with_pivots(columns+[escape], prime)
        second, pivots, independent = sextic.rank_with_pivots(
            columns+[escape, defect], prime)
        assert (first, second) == (42, 43)
        assert independent[-2:] == [64, 65]
        ranks[str(prime)] = {'old84_plus_escape': first,
                             'with_original_residual': second}
        if prime == 65521:
            chosen_rows, chosen_cols = pivots, independent
    all_columns = columns+[escape, defect]
    matrix = [[all_columns[j].get(key, (0, 0))[component]
               for key, component in chosen_rows] for j in chosen_cols]
    rational = exact.solve(matrix, [0]*(len(chosen_cols)-1)+[1])
    scale = math.lcm(*(value.denominator for value in rational))
    weights = [int(value*scale) for value in rational]
    divisor = math.gcd(*weights)
    weights = [value//divisor for value in weights]
    def response(column):
        return sum(weight*column.get(key, (0, 0))[component]
                   for (key, component), weight in zip(chosen_rows, weights))
    assert all(response(column) == 0 for column in columns)
    assert response(escape) == 0
    residual_response = response(defect)
    assert residual_response != 0
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-old84-escape-dual-v1',
        'passed': True,
        'selected_original_residual_keys': len(defect),
        'ranks': ranks,
        'exact_zero_old84_responses': 64,
        'exact_zero_k3_escape_response': True,
        'exact_original_residual_response': residual_response,
        'dual_terms': [[*key, component, weight]
                       for (key, component), weight in zip(chosen_rows, weights)
                       if weight],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Second selected-row functional after one full-grade-two k3 freedom. Other k3 kernel directions and old 36/126 or vector k4 channels are not excluded.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'support': len(report['dual_terms']),
                      'response': residual_response}), flush=True)


if __name__ == '__main__':
    main()
