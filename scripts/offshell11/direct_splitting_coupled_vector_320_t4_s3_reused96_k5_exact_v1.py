#!/usr/bin/env python3
"""Exact rational lift of the s3 96-row k5 image screen."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_witness_v1 as exact

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SCREEN = BASE / 'coupled_vector_320_t4_s3_reused96_k5_screen_v1.json'
RESIDUAL = BASE / 'coupled_vector_320_t4_s3_grade4_reused96_holdout_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): tuple(row[3:]) for row in rows
            if row[3] or row[4]}


def main():
    assert not OUT.exists()
    screen = json.loads(SCREEN.read_text())
    residual = json.loads(RESIDUAL.read_text())
    assert screen['passed'] and residual['passed']
    assert all(rank['image'] == rank['augmented'] == 52
               for rank in screen['ranks'].values())
    rhs = image(residual['residual_rows'])
    assert len(rhs) == 96
    bindings = {Path(__file__), SCREEN, RESIDUAL, Path(exact.__file__)}
    columns, scales = {}, {}
    paths = list(BASE.glob('coupled_vector_320_t4_s2_grade4_holdout_old_k5_*_v2.json'))
    paths += [BASE / f'coupled_vector_320_t4_s2_grade4_holdout_{kind}_k5_v2.json'
              for kind in ('vector9', 'scalar')]
    for path in sorted(paths):
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['target_keys'] == 96
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            items = json.load(handle)['columns']
        for item in items:
            if 'branch' in receipt:
                label = f'old_k5_{receipt["branch"]}_copy{item["copy"]}'
            elif 'vector9' in path.name:
                label = f'vector_k5_vector9_copy{item["copy"]}'
            else:
                label = f'vector_k5_scalar_copy{item["copy"]}_leg{item["null_leg"]}'
            assert label not in columns
            columns[label] = image(item['rows'])
            scales[label] = item.get('integer_source_scale', 1)
    assert len(columns) == screen['source_columns'] == 153
    labels = screen['independent_labels']
    pivots = screen['minor_rows']
    assert len(labels) == len(pivots) == 52
    assert len(set(labels)) == 52
    matrix = [[columns[label].get(tuple(row[:3]), (0, 0))[row[3]]
               for label in labels] for row in pivots]
    target = [-rhs.get(tuple(row[:3]), (0, 0))[row[3]] for row in pivots]
    coefficients = exact.solve(matrix, target)
    assert len(coefficients) == 52
    common = lcm(*(value.denominator for value in coefficients))
    accumulator = defaultdict(lambda: [0, 0])
    for label, coefficient in zip(labels, coefficients):
        if not coefficient:
            continue
        multiplier = coefficient.numerator * (common // coefficient.denominator)
        for key, pair in columns[label].items():
            slot = accumulator[key]
            slot[0] += multiplier * pair[0]
            slot[1] += multiplier * pair[1]
    for key, pair in rhs.items():
        slot = accumulator[key]
        slot[0] += common * pair[0]
        slot[1] += common * pair[1]
    nonzero = [[*key, *pair] for key, pair in sorted(accumulator.items())
               if any(pair)]
    terms = []
    for label, coefficient in zip(labels, coefficients):
        if not coefficient:
            continue
        abstract = coefficient * scales[label] / residual['integer_source_multiplier']
        terms.append({
            'label': label,
            'integer_scaled_image_coefficient': [coefficient.numerator,
                                                 coefficient.denominator],
            'abstract_source_coefficient': [abstract.numerator, abstract.denominator],
            'integer_source_scale': scales[label],
        })
    report = {
        'schema': 'coupled-vector-320-t4-s3-reused96-k5-exact-v1',
        'passed': True,
        'exact_zero': not nonzero,
        'source_columns': len(columns),
        'chosen_columns': len(labels),
        'nonzero_terms': len(terms),
        'common_integer_image_multiplier': common,
        'target_keys': len(rhs),
        'nonzero_components': len(nonzero),
        'first_nonzero': nonzero[:8],
        'terms': terms,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Exact rational cancellation only on 96 reused s3 grade-four '
                     'holdout rows. The prior grade-four guard, full selected '
                     'target, grade-five spill, source constraints and '
                     'irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not nonzero, 'terms': len(terms),
                      'nonzero': len(nonzero), 'common_bits': common.bit_length()}))


if __name__ == '__main__':
    main()
