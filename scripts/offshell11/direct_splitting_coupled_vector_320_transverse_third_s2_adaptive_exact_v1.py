#!/usr/bin/env python3
"""Adaptive exact selected correction search for the s2 third defect."""
import gzip, hashlib, json, sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_transverse_third_s2_defect_sparse_v1.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s2_adaptive_exact_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    labels, columns, bindings = [], [], [DEFECT, Path(__file__)]
    receipts = sorted(BASE.glob('coupled_transverse_third_s2_selected_k*.json'))
    assert len(receipts) == 31
    for path in receipts:
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, binary))
    assert len(columns) == len(set(labels)) == 104
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    assert len(defect) == 98128
    sample = set(sorted(defect)[::64])
    rounds = []
    for iteration in range(1, 9):
        cols = [{key: pair for key, pair in col.items() if key in sample}
                for col in columns]
        rhs_sample = {key: pair for key, pair in defect.items() if key in sample}
        rank, pivots, selected = sextic.rank_with_pivots(cols, 65521)
        augmented = sextic.rank_with_pivots(cols+[rhs_sample], 65521)[0]
        status = {'round': iteration, 'sample_keys': len(sample),
                  'sample_image_rank': rank, 'sample_augmented_rank': augmented}
        if augmented > rank:
            rounds.append(status)
            break
        matrix = [[columns[j].get(key, (0, 0))[component] for j in selected]
                  for key, component in pivots]
        rhs = [-defect.get(key, (0, 0))[component]
               for key, component in pivots]
        coefficients = solve(matrix, rhs)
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
        rounds.append(status)
        print('round', status, flush=True)
        if not bad:
            terms = [[j, *labels[j], value.numerator, value.denominator]
                     for j, value in zip(selected, coefficients) if value]
            report = {
                'schema': 'direct-splitting-coupled-vector-320-transverse-third-s2-adaptive-exact-v1',
                'passed': True,
                'selected_image_candidate_rank': rank,
                'old_source_columns': len(columns),
                'nonzero_old_theta8_correction_terms': terms,
                'all_selected_target_keys_checked': len(defect),
                'all_selected_real_and_imaginary_residuals_zero': True,
                'rounds': rounds,
                'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
                'boundary': 'Exact cancellation on all original selected s2 defect keys. Off-support spill and full-coordinate lift remain open.',
            }
            OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
            print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                              'sha256': sha(OUT), 'terms': len(terms), 'rank': rank}))
            return
        sample.update(bad[:256])
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s2-adaptive-exact-v1',
        'passed': False, 'rounds': rounds,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': 'No witness from this adaptive screen. Modular nonmembership is not a characteristic-zero no-go certificate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'passed': False, 'rounds': rounds}))

if __name__ == '__main__':
    main()
