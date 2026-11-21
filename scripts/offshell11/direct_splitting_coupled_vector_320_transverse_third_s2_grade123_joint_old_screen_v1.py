#!/usr/bin/env python3
"""Joint old k1/k2/k3 screen for the s2 grade-one spill and preserved rows."""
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
K1 = BASE/'coupled_vector_320_transverse_third_s2_grade1_k1_screen_v1.json'
K2 = BASE/'coupled_vector_320_transverse_third_s2_grade1_k2_screen_v1.json'
G2 = BASE/'coupled_vector_320_transverse_third_s2_grade2_old_spill_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade123_joint_old_screen_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    binary = ROOT/receipt['payload']
    assert sha(binary) == receipt['payload_sha256']
    with gzip.open(binary, 'rt') as handle:
        payload = json.load(handle)
    return payload, binary

def column(rows):
    return {(a, alpha, mask): (re, im)
            for a, alpha, mask, re, im in rows}

def main():
    assert not OUT.exists()
    grade1_k1, binary1 = load(K1)
    grade1_k2, binary2 = load(K2)
    grade2, binary3 = load(G2)
    columns = {}
    for label, rows in zip(grade1_k1['labels'], grade1_k1['columns']):
        columns[tuple(label)] = column(rows)
    assert len(columns) == 15
    for label, rows in zip(grade1_k2['labels'], grade1_k2['columns']):
        key = tuple(label)
        assert key not in columns
        columns[key] = column(rows)
    assert len(columns) == 31
    for label, rows in zip(grade2['labels'], grade2['columns']):
        key = tuple(label)
        other = column(rows)
        if key in columns:
            assert not (columns[key].keys() & other.keys())
            columns[key].update(other)
        else:
            columns[key] = other
    assert len(columns) == 58
    bindings = [K1, K2, G2, binary1, binary2, binary3, Path(__file__)]
    grade3_count = 0
    for path in BASE.glob('coupled_transverse_third_s2_selected_k3_*.json'):
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            key = item['k'], item['branch'], item['copy']
            assert key in columns
            other = column(row for row in item['rows']
                           if (row[2]&65535).bit_count() == 3)
            assert not (columns[key].keys() & other.keys())
            columns[key].update(other)
            grade3_count += 1
        bindings.extend((path, binary))
    assert grade3_count == 27
    labels = sorted(columns)
    vectors = [columns[label] for label in labels]
    rhs = column(grade1_k1['rhs'])
    assert len(rhs) == 33184
    ranks = {}
    for prime in (65521, 65537):
        a = sextic.rank_with_pivots(vectors, prime)[0]
        b = sextic.rank_with_pivots(vectors+[rhs], prime)[0]
        ranks[str(prime)] = [a, b]
        print(prime, a, b, flush=True)
    report = {'schema': 'coupled-vector-320-s2-grade123-joint-old-screen-v1',
              'passed': True, 'old_channels': len(vectors),
              'grade1_full_spill_rows': len(rhs),
              'grade2_sampled_rows': len(grade2['rhs']),
              'grade3_source_columns': grade3_count,
              'two_prime_image_augmented_ranks': ranks,
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              'boundary': 'Joint necessary gate: cancel the complete grade-one spill while preserving sampled grade-two and original selected grade-three rows. Unselected grade-two/three rows, grade-zero effects and vector channels remain separate.'}
    if all(a == b for a, b in ranks.values()):
        rank, pivots, selected = sextic.rank_with_pivots(vectors, 65521)
        matrix = [[vectors[j].get(key, (0, 0))[component]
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
                for key, pair in vectors[j].items():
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
