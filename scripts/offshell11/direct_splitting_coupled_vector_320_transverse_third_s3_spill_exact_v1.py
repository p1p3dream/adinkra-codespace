#!/usr/bin/env python3
"""Exact selected correction delta canceling the transverse s^3 spill."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_s3_spill_joint_rank_v1 as joint
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 import solve

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
RANK = BASE/'coupled_vector_320_transverse_third_s3_spill_joint_rank_v1.json'
SPILL = BASE/'coupled_vector_320_transverse_third_s3_full_residual_v2.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s3_spill_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    rank = json.loads(RANK.read_text())
    assert rank['passed'] and all(x['spill_new_direction'] == 0
                                  for x in rank['two_prime_results'].values())
    original, original_paths = joint.load('coupled_transverse_third_s3_selected_')
    spill, spill_paths = joint.load('coupled_transverse_third_s3_spill_selected_')
    labels = sorted(set(original) | set(spill))
    assert len(labels) == 107
    columns = []
    for label in labels:
        col = dict(original.get(label, {}))
        assert not set(col).intersection(spill.get(label, {}))
        col.update(spill.get(label, {}))
        columns.append(col)
    with gzip.open(SPILL, 'rt') as handle:
        rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in rows}
    image_rank, pivots, selected = sextic.rank_with_pivots(columns, 65521)
    assert image_rank == len(pivots) == len(selected) == 20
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
        if not coefficient:
            continue
        for key, pair in columns[j].items():
            residual[key][0] += coefficient*pair[0]
            residual[key][1] += coefficient*pair[1]
    bad = [(key, pair) for key, pair in residual.items() if pair[0] or pair[1]]
    assert not bad, bad[:3]
    terms = [[j, *labels[j], value.numerator, value.denominator]
             for j, value in zip(selected, coefficients) if value]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-spill-exact-v1',
        'passed': True,
        'joint_source_columns': len(columns),
        'joint_selected_image_rank': image_rank,
        'nonzero_old_theta8_delta_terms': terms,
        'selected_and_spill_keys_checked': len(residual),
        'all_selected_real_and_imaginary_residuals_zero': True,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     [RANK, SPILL, Path(joint.__file__), Path(__file__),
                      *original_paths, *spill_paths]},
        'boundary': ('Exact correction delta on original selected rows and '
                     'all known grade-seven spill rows. A full-coordinate '
                     'replay is required to rule out new off-support spill.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'terms': terms, 'keys': len(residual)}))


if __name__ == '__main__':
    main()
