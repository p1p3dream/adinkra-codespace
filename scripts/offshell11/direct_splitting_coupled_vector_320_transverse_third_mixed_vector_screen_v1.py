#!/usr/bin/env python3
"""Test exact mixed third defects against old plus vector9 theta8 images."""
import argparse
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

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('power', type=int, choices=(1, 2))
    parser.add_argument('--k4', action='store_true')
    args = parser.parse_args()
    power = args.power
    grade = 3 if power == 1 else 5
    defect_path = BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    vector_path = BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k{grade}_selected_image_v1.json'
    suffix = 'old_plus_vector9_k4scalar' if args.k4 else 'old_plus_vector9'
    output = BASE/f'coupled_vector_320_transverse_third_s{power}_{suffix}_selected_screen_v1.json'
    assert not output.exists()
    labels, columns, bindings = [], [], [defect_path, vector_path, Path(__file__)]
    receipts = sorted(BASE.glob(f'coupled_transverse_third_s{power}_selected_k*.json'))
    assert len(receipts) == (31 if power == 2 else 33)
    for path in receipts:
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            labels.append(['old', item['k'], item['branch'], item['copy']])
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, binary))
    old_count = len(columns)
    assert old_count == (111 if power == 1 else 104)
    receipt = json.loads(vector_path.read_text())
    assert receipt['passed'] and receipt['columns'] == 6
    binary = ROOT/receipt['payload']
    assert sha(binary) == receipt['payload_sha256']
    with gzip.open(binary, 'rt') as handle:
        items = json.load(handle)['columns']
    for item in items:
        labels.append(['vector9', item['grade'], item['copy']])
        columns.append({(a, alpha, mask): (re, im)
                        for a, alpha, mask, re, im in item['rows']})
    bindings.append(binary)
    if args.k4:
        k4_path = BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k4_scalar_selected_image_v1.json'
        k4_receipt = json.loads(k4_path.read_text())
        assert k4_receipt['passed'] and k4_receipt['columns'] == 10
        k4_binary = ROOT/k4_receipt['payload']
        assert sha(k4_binary) == k4_receipt['payload_sha256']
        with gzip.open(k4_binary, 'rt') as handle:
            k4_items = json.load(handle)['columns']
        for item in k4_items:
            labels.append(['scalar', 4, item['copy'], item['null_leg']])
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((k4_path, k4_binary))
    with gzip.open(defect_path, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    assert len(defect) == (98858 if power == 1 else 98128)
    sample = set(sorted(defect)[::64])
    rounds = []
    for iteration in range(1, 7):
        sampled = [{key: pair for key, pair in col.items() if key in sample}
                   for col in columns]
        rhs = {key: pair for key, pair in defect.items() if key in sample}
        ranks = {}
        for prime in (65521, 65537):
            r = sextic.rank_with_pivots(sampled, prime)[0]
            a = sextic.rank_with_pivots(sampled+[rhs], prime)[0]
            ranks[str(prime)] = [r, a]
        status = {'round': iteration, 'sample_keys': len(sample),
                  'two_prime_ranks_image_augmented': ranks}
        rounds.append(status)
        print('round', status, flush=True)
        if any(a > r for r, a in ranks.values()):
            break
        rank, pivots, selected = sextic.rank_with_pivots(sampled, 65521)
        matrix = [[columns[j].get(key, (0, 0))[component] for j in selected]
                  for key, component in pivots]
        rhs_exact = [-defect.get(key, (0, 0))[component]
                     for key, component in pivots]
        coefficients = solve(matrix, rhs_exact)
        residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
        for key, pair in defect.items():
            residual[key][0] += pair[0]
            residual[key][1] += pair[1]
        for j, coefficient in zip(selected, coefficients):
            if coefficient:
                for key, pair in columns[j].items():
                    residual[key][0] += coefficient*pair[0]
                    residual[key][1] += coefficient*pair[1]
        bad = [key for key, pair in residual.items() if pair[0] or pair[1]]
        status['full_selected_residual_keys'] = len(bad)
        if not bad:
            terms = [{'label': labels[j], 'numerator': value.numerator,
                      'denominator': value.denominator}
                     for j, value in zip(selected, coefficients) if value]
            report = {'schema': f'coupled-vector-320-transverse-third-s{power}-old-plus-vector9-selected-screen-v1',
                      'passed': True, 'selected_cancellation': True,
                      'old_columns': old_count, 'vector_columns': len(columns)-old_count,
                      'selected_target_keys': len(defect), 'rank': rank,
                      'terms': terms, 'rounds': rounds,
                      'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
                      'boundary': 'Exact cancellation on original selected keys only. Off-support spill, full-coordinate lift, and physical quotient remain open.'}
            output.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
            print(json.dumps({'receipt': str(output.relative_to(ROOT)),
                              'sha256': sha(output), 'passed': True,
                              'terms': len(terms), 'rank': rank}), flush=True)
            return
        sample.update(bad[:256])
    report = {'schema': f'coupled-vector-320-transverse-third-s{power}-old-plus-vector9-selected-screen-v1',
              'passed': True, 'selected_cancellation': False,
              'old_columns': old_count, 'vector_columns': len(columns)-old_count,
              'rounds': rounds,
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              'boundary': 'This screen does not certify nonmembership: additional vector channels and exact characteristic-zero rank remain to test.'}
    output.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(output.relative_to(ROOT)),
                      'sha256': sha(output), 'selected_cancellation': False,
                      'rounds': rounds}), flush=True)

if __name__ == '__main__':
    main()
