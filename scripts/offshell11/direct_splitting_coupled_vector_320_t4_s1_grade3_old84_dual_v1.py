#!/usr/bin/env python3
"""Exact selected-coordinate functional excluding all old k4 84 copies."""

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
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28), (28, 32))
OUT = BASE/'coupled_vector_320_t4_s1_grade3_old84_dual_v1.json'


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


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), Path(exact.__file__), Path(sextic.__file__)]
    defect_receipt, defect_data = load(DEFECT, bindings)
    assert defect_receipt['nonzero_selected_grade3_residual_keys'] == 26792
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_data['rows']}
    columns = []
    labels = []
    for start, stop in GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_84_{start}_{stop}_probe_v1.json'
        receipt, data = load(path, bindings)
        assert receipt['copies'] == list(range(start, stop))
        for item in data['columns']:
            labels.append((item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
    assert len(columns) == len(labels) == 64
    ranks = {}
    for prime in (65521, 65537):
        rank, _, _ = sextic.rank_with_pivots(columns, prime)
        augmented, pivots, independent = sextic.rank_with_pivots(columns+[defect], prime)
        assert (rank, augmented) == (41, 42)
        assert independent[-1] == len(columns)
        ranks[str(prime)] = {'image': rank, 'with_residual': augmented}
        if prime == 65521:
            chosen_rows, chosen_cols = pivots, independent
    matrix = [[(columns+[defect])[j].get(key, (0, 0))[component]
               for key, component in chosen_rows]
              for j in chosen_cols]
    rational = exact.solve(matrix, [0]*(len(chosen_cols)-1)+[1])
    scale = math.lcm(*(value.denominator for value in rational))
    weights = [int(value*scale) for value in rational]
    divisor = math.gcd(*weights)
    weights = [value//divisor for value in weights]
    response = sum(weight*defect.get(key, (0, 0))[component]
                   for (key, component), weight in zip(chosen_rows, weights))
    assert response != 0
    assert all(sum(weight*column.get(key, (0, 0))[component]
                   for (key, component), weight in zip(chosen_rows, weights)) == 0
               for column in columns)
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-old84-dual-v1',
        'passed': True,
        'scope': 'All 64 old theta-ten k4 84p/84n channels on the nonzero 1/256 grade-three residual rows',
        'ranks': ranks,
        'selected_residual_keys': len(defect),
        'source_columns': len(columns),
        'dual_terms': [[*key, component, weight]
                       for (key, component), weight in zip(chosen_rows, weights)
                       if weight],
        'exact_zero_responses': len(columns),
        'exact_residual_response': response,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'This excludes only the old k4 84 channels on the selected residual. Old 36/126 and vector-parent channels, zero-residual probe rows, full grade three, grade four, source constraints, and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'dual_support': len(report['dual_terms']),
                      'response': response}), flush=True)


if __name__ == '__main__':
    main()
