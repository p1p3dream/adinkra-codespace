#!/usr/bin/env python3
"""Exact selected old theta8 correction for the transverse s^3 third defect."""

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
RANK = BASE/'coupled_vector_320_transverse_third_s3_old_rank_v1.json'
DEFECT = BASE/'coupled_vector_320_transverse_third_s3_defect_sparse_v1.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s3_old_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rank_receipt = json.loads(RANK.read_text())
    assert rank_receipt['passed']
    labels = []
    columns = []
    bindings = [RANK, DEFECT, Path(__file__)]
    for path in sorted(BASE.glob('coupled_transverse_third_s3_selected_*.json')):
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            rows = json.load(handle)['columns']
        for item in rows:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, binary))
    assert len(columns) == 104 and len(set(labels)) == 104
    assert sorted(labels) == sorted(tuple(x) for x in rank_receipt['source_labels'])
    with gzip.open(DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    rank, pivots, selected = sextic.rank_with_pivots(columns, 65521)
    assert rank == len(pivots) == len(selected) == 17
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
    terms = [[j, *labels[j], value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-old-exact-v1',
        'passed': True,
        'old_source_columns': len(columns),
        'selected_image_rank': rank,
        'nonzero_old_theta8_correction_terms': terms,
        'selected_target_coordinate_keys_checked': len(residual),
        'all_selected_real_and_imaginary_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': ('Exact cancellation on all selected support rows of '
                     'the s-cubed third defect. Off-sample target rows, full '
                     'transverse third lift, source constraints and physical '
                     'quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'keys': len(residual),
                      'labels': [x[1:4] for x in terms]}))


if __name__ == '__main__':
    main()
