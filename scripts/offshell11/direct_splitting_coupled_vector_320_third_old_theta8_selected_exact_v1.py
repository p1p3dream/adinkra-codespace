#!/usr/bin/env python3
"""Exact selected theta8 correction for the fixed third-order defect."""

import glob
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
K01 = BASE/'coupled_third_old_theta8_k0k1_selected_image_v1.json'
RANK = BASE/'coupled_vector_320_theta2_third_old_theta8_selected_rank_v1.json'
DEFECT = BASE/'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'
OUT = BASE/'coupled_vector_320_theta2_third_old_theta8_selected_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rank_receipt = json.loads(RANK.read_text())
    assert rank_receipt['passed']
    receipts = [K01]+[Path(p) for p in glob.glob(str(BASE/'coupled_third_selected_*_v1.json'))]
    source = {}
    meta = {}
    for receipt_path in sorted(receipts):
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        with gzip.open(ROOT/receipt['payload'], 'rt') as handle:
            records = json.load(handle)['columns']
        for row in records:
            label = (row['k'], row['branch'], row['copy'])
            column = {(a, alpha, mask): (re, im)
                      for a, alpha, mask, re, im in row['rows']}
            if label in source:
                assert source[label] == column
            else:
                source[label] = column
                meta[label] = row.get('filtered_source_support',
                                      row.get('source_support'))
    labels = sorted(source)
    columns = [source[label] for label in labels]
    assert len(columns) == 107
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    rank, pivots, selected = sextic.rank_with_pivots(columns, 65521)
    assert rank == len(pivots) == len(selected) == 20
    matrix = [[columns[j].get(key, (0, 0))[component] for j in selected]
              for key, component in pivots]
    rhs = [-defect.get(key, (0, 0))[component]
           for key, component in pivots]
    coefficients = solve(matrix, rhs)
    residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
    for key, pair in defect.items():
        residual[key][0] += pair[0]
        residual[key][1] += pair[1]
    for j, value in zip(selected, coefficients):
        if not value:
            continue
        for key, pair in columns[j].items():
            residual[key][0] += value*pair[0]
            residual[key][1] += value*pair[1]
    bad = [(key, tuple(pair)) for key, pair in residual.items()
           if pair[0] or pair[1]]
    assert not bad, bad[:3]
    terms = [[j, *labels[j], value.numerator, value.denominator,
              meta[labels[j]]]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-third-old-theta8-selected-exact-v1',
        'passed': True,
        'old_source_columns': len(columns),
        'selected_image_rank': rank,
        'nonzero_old_theta8_correction_terms': terms,
        'selected_target_coordinate_keys_checked': len(residual),
        'all_selected_real_and_imaginary_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (RANK, DEFECT, Path(__file__))},
        'boundary': ('Exact cancellation on every selected support row of '
                     'the fixed third defect. Full theta7 target rows, '
                     'vector theta8 corrections, earlier correction '
                     'freedom and physical quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'keys': len(residual),
                      'labels': [x[1:4] for x in terms]}))


if __name__ == '__main__':
    main()
