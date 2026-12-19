#!/usr/bin/env python3
"""Exact old correction delta on a sampled full grade-five spill."""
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
SCREEN = BASE/'coupled_vector_320_transverse_third_s1_grade5_old_spill_screen_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s1_grade5_old_delta_exact_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    receipt = json.loads(SCREEN.read_text())
    assert receipt['passed'] and all(pair == [20, 20]
                                     for pair in receipt['two_prime_image_augmented_ranks'].values())
    binary = ROOT/receipt['payload']
    assert sha(binary) == receipt['payload_sha256']
    with gzip.open(binary, 'rt') as handle:
        payload = json.load(handle)
    labels = [tuple(x) for x in payload['labels']]
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in rows}
               for rows in payload['columns']]
    rhs = {(a, alpha, mask): (re, im)
           for a, alpha, mask, re, im in payload['rhs']}
    assert len(columns) == 43 and len(rhs) == receipt['sampled_spill_rows']
    rank, pivot_rows, selected = sextic.rank_with_pivots(columns, 65521)
    assert rank == 20
    matrix = [[columns[j].get(key, (0, 0))[component]
               for j in selected] for key, component in pivot_rows]
    target = [-rhs.get(key, (0, 0))[component]
              for key, component in pivot_rows]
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
    bad = [key for key, pair in residual.items() if pair[0] or pair[1]]
    terms = [[*labels[j], value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {'schema': 'coupled-vector-320-s1-grade5-old-delta-exact-v1',
              'passed': not bad, 'sampled_spill_rows': len(rhs),
              'sampled_old_image_rank': rank,
              'nonzero_correction_terms': terms,
              'nonzero_sample_residuals': len(bad),
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (SCREEN, binary, Path(__file__))},
              'boundary': 'Exact cancellation on sampled grade-five spill rows only. Full grade-five replay, preservation of other grades and vector corrections remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'terms': len(terms),
                      'bad': len(bad)}), flush=True)

if __name__ == '__main__':
    main()
