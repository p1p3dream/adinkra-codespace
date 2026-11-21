#!/usr/bin/env python3
"""Exact theta6 correction for the selected transverse mixed defect."""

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
import direct_splitting_coupled_vector_320_transverse_mixed_second_screen_v1 as screen

BASE = screen.BASE
OLD = BASE / 'theta6_image.json'
OUT = BASE / 'coupled_vector_320_transverse_mixed_second_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    receipt = json.loads(screen.OUT.read_text())
    assert old['passed'] and receipt['passed']
    assert all(item['new_direction'] == 0 for item in
               receipt['two_prime_old_fourform_theta6_rank'].values())
    with gzip.open(sextic.SELECTED_PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    columns = [{(a, alpha, mask): (re, im) for a, alpha, mask, re, im in rows}
               for rows in data['columns']]
    with gzip.open(screen.PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    defect = {(a, alpha, mask): (re, im) for a, alpha, mask, re, im in data['rows']}
    selected = old['compact_rank_witness']['columns']
    rows = old['compact_rank_witness']['rows']
    assert len(selected) == len(rows) == 82
    matrix = [[columns[j].get((a, alpha, mask), (0, 0))[component]
               for j in selected] for a, alpha, mask, component in rows]
    rhs = [-defect.get((a, alpha, mask), (0, 0))[component]
           for a, alpha, mask, component in rows]
    coefficients = solve(matrix, rhs)
    residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
    for key, pair in defect.items():
        residual[key][0] += pair[0]
        residual[key][1] += pair[1]
    for j, value in zip(selected, coefficients):
        if value:
            for key, pair in columns[j].items():
                residual[key][0] += value * pair[0]
                residual[key][1] += value * pair[1]
    assert all(pair == [0, 0] for pair in residual.values())
    terms = [[j, value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-mixed-second-exact-v1',
        'passed': True,
        'nonzero_old_fourform_theta6_terms': terms,
        'selected_target_coordinate_keys_checked': len(residual),
        'all_selected_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (OLD, sextic.SELECTED_PAYLOAD, screen.OUT, screen.PAYLOAD,
                      Path(__file__))},
        'boundary': ('Exact selected-coordinate correction only. The full '
                     'theta5 target residual and later equations are not '
                     'yet replayed.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'keys': len(residual)}))


if __name__ == '__main__':
    main()
