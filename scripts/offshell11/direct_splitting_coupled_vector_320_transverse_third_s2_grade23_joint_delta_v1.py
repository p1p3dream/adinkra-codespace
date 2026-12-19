#!/usr/bin/env python3
"""Exact joint old delta on original grade-three keys and grade-two spill sample."""
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SPILL = BASE/'coupled_vector_320_transverse_third_s2_grade2_old_spill_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade23_joint_delta_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    item = json.loads(SPILL.read_text())
    assert item['passed'] and item['old_channels'] == 43
    binary = ROOT/item['payload']
    assert sha(binary) == item['payload_sha256']
    with gzip.open(binary, 'rt') as handle:
        payload = json.load(handle)
    labels = [tuple(x) for x in payload['labels']]
    assert len(labels) == 43
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in rows}
               for rows in payload['columns']]
    rhs = {(a, alpha, mask): (re, im)
           for a, alpha, mask, re, im in payload['rhs']}
    bindings = [SPILL, binary, Path(__file__)]
    grade3 = {}
    for path in BASE.glob('coupled_transverse_third_s2_selected_k3_*.json'):
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        data = ROOT/receipt['payload']
        assert sha(data) == receipt['payload_sha256']
        with gzip.open(data, 'rt') as handle:
            items = json.load(handle)['columns']
        for col in items:
            label = col['k'], col['branch'], col['copy']
            assert label not in grade3
            grade3[label] = {(a, alpha, mask): (re, im)
                             for a, alpha, mask, re, im in col['rows']
                             if (mask&65535).bit_count() == 3}
        bindings.extend((path, data))
    assert len(grade3) == 27
    keys3 = set()
    for label, column in zip(labels, columns):
        if label[0] == 3:
            other = grade3[label]
            assert not (column.keys() & other.keys())
            column.update(other)
            keys3.update(other)
    assert keys3
    ranks = {}
    for prime in (65521, 65537):
        a = sextic.rank_with_pivots(columns, prime)[0]
        b = sextic.rank_with_pivots(columns+[rhs], prime)[0]
        ranks[str(prime)] = [a, b]
        print(prime, a, b, flush=True)
    report = {'schema': 'coupled-vector-320-s2-grade23-joint-delta-v1',
              'passed': True, 'old_channels': 43,
              'original_grade3_keys_with_nonzero_k3_image': len(keys3),
              'sampled_grade2_spill_rows': len(rhs),
              'two_prime_image_augmented_ranks': ranks,
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              'boundary': 'Joint necessary gate: keep every original grade-three selected coordinate zero while cancelling sampled grade-two spill. A full-coordinate correction and adjacent-grade effects remain separate.'}
    if all(a == b for a, b in ranks.values()):
        rank, pivots, selected = sextic.rank_with_pivots(columns, 65521)
        matrix = [[columns[j].get(key, (0, 0))[component]
                   for j in selected] for key, component in pivots]
        target = [-rhs.get(key, (0, 0))[component]
                  for key, component in pivots]
        coefficients = solve(matrix, target)
        residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
        for key, pair in rhs.items():
            residual[key][0] += pair[0]
            residual[key][1] += pair[1]
        for j, coefficient in zip(selected, coefficients):
            if coefficient:
                for key, pair in columns[j].items():
                    residual[key][0] += coefficient*pair[0]
                    residual[key][1] += coefficient*pair[1]
        bad = sum(bool(x or y) for x, y in residual.values())
        report['exact_sample_residual_keys'] = bad
        report['exact_terms'] = [[*labels[j], value.numerator, value.denominator]
                                 for j, value in zip(selected, coefficients) if value]
        report['exact_sample_passed'] = bad == 0
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'exact_passed': report.get('exact_sample_passed'),
                      'terms': len(report.get('exact_terms', []))}), flush=True)

if __name__ == '__main__':
    main()
