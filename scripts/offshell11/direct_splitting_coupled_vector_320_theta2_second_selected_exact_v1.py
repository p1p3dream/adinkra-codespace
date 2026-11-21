#!/usr/bin/env python3
"""Exact sampled theta6 correction for the coupled theta2 second defect."""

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

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE / 'theta6_image.json'
DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_v1.json'
DEFECT_PAYLOAD = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_vector_320_theta2_second_selected_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    defect_receipt = json.loads(DEFECT.read_text())
    assert old['passed'] and defect_receipt['passed']
    with gzip.open(sextic.SELECTED_PAYLOAD, 'rt') as handle:
        payload = json.load(handle)
    columns = [{(a, alpha, mask): (re, im)
                for a, alpha, mask, re, im in records}
               for records in payload['columns']]
    with gzip.open(DEFECT_PAYLOAD, 'rt') as handle:
        defect_payload = json.load(handle)
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_payload['rows']
              if sextic.selected(a, alpha, mask)}
    selected = old['compact_rank_witness']['columns']
    rows = old['compact_rank_witness']['rows']
    assert len(selected) == len(rows) == 82
    matrix = [[columns[j].get((a, alpha, mask), (0, 0))[component]
               for j in selected]
              for a, alpha, mask, component in rows]
    rhs = [-defect.get((a, alpha, mask), (0, 0))[component]
           for a, alpha, mask, component in rows]
    coefficient = solve(matrix, rhs)
    print('solved', len(coefficient),
          'nonzero', sum(bool(x) for x in coefficient), flush=True)
    residual = defaultdict(lambda: [Fraction(0), Fraction(0)])
    for key, value in defect.items():
        residual[key][0] += value[0]
        residual[key][1] += value[1]
    for j, x in zip(selected, coefficient):
        if not x:
            continue
        for key, pair in columns[j].items():
            residual[key][0] += x*pair[0]
            residual[key][1] += x*pair[1]
    bad = [(key, tuple(value)) for key, value in residual.items()
           if value[0] or value[1]]
    assert not bad, bad[:3]
    terms = [[j, x.numerator, x.denominator]
             for j, x in zip(selected, coefficient) if x]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-selected-exact-v1',
        'passed': True,
        'fixed_first_lift_representative': True,
        'sample_rule': old['selected_row_rule'],
        'selected_theta6_correction_columns': len(selected),
        'nonzero_old_fourform_theta6_terms': terms,
        'selected_target_coordinate_keys_checked': len(residual),
        'all_sampled_real_and_imaginary_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (OLD, sextic.SELECTED_PAYLOAD,
                               DEFECT, DEFECT_PAYLOAD, Path(__file__))},
        'boundary': ('Exact solution on every archived sampled theta5 target '
                     'coordinate. It is not a full-row second lift: unsampled '
                     'target equations and vector theta6 corrections remain '
                     'open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': len(terms), 'selected_keys': len(residual)}))


if __name__ == '__main__':
    main()
