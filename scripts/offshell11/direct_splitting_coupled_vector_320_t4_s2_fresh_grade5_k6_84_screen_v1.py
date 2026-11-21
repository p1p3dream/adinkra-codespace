#!/usr/bin/env python3
"""Exact selected grade-five k6 old-84 screen for the s2 residual."""

import argparse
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
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior_screen

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'
GROUPS = ((0, 1), (1, 5), (5, 9), (9, 13), (13, 17),
          (17, 21), (21, 25), (25, 29), (29, 32))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)


def image(rows):
    return {tuple(row[:3]): (row[3], row[4]) for row in rows
            if row[3] or row[4]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--upto', type=int, choices=tuple(stop for _, stop in GROUPS), required=True)
    args = parser.parse_args()
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    baseline = image(residual['residual_rows'])
    assert len(baseline) == 96
    bindings = {Path(__file__), Path(prior_screen.__file__),
                Path(prior_screen.exact.__file__), RESIDUAL}
    columns = []
    labels = []
    scales = []
    for start, stop in GROUPS:
        if stop > args.upto:
            break
        for branch in ('84p', '84n'):
            path = BASE / f'coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_{start}_{stop}_v1.json'
            receipt, payload = load(path, bindings)
            assert receipt['branch'] == branch and receipt['copies'] == list(range(start, stop))
            assert receipt['target_keys'] == 96
            for item in payload['columns']:
                columns.append(image(item['rows']))
                labels.append(f'old_k6_{branch}_copy{item["copy"]}')
                scales.append(item['integer_source_scale'])
    assert len(columns) == 2 * args.upto
    ranks = {}
    first = None
    for prime in (65521, 65537):
        screen = prior_screen.dense_rank(columns, baseline, prime)
        ranks[str(prime)] = [screen['joint_image_rank'], screen['with_grade4_residual']]
        if prime == 65521:
            first = screen
    terms = []
    exact_zero = False
    nonzero = []
    common = None
    if ranks['65521'][0] == ranks['65521'][1]:
        indices = first['independent_indices']
        pivots = first['minor_rows']
        assert len(indices) == len(pivots) == ranks['65521'][0]
        chosen = [columns[index] for index in indices]
        matrix = [[col.get(tuple(row[:3]), (0, 0))[row[3]]
                   for col in chosen] for row in pivots]
        rhs = [-baseline.get(tuple(row[:3]), (0, 0))[row[3]] for row in pivots]
        coefficients = prior_screen.exact.solve(matrix, rhs)
        common = lcm(*(item.denominator for item in coefficients))
        out = defaultdict(lambda: [0, 0])
        for column, coefficient in zip(chosen, coefficients):
            if not coefficient:
                continue
            factor = coefficient.numerator * (common // coefficient.denominator)
            for key, pair in column.items():
                slot = out[key]
                slot[0] += factor * pair[0]
                slot[1] += factor * pair[1]
        for key, pair in baseline.items():
            slot = out[key]
            slot[0] += common * pair[0]
            slot[1] += common * pair[1]
        nonzero = [[*key, *out[key]] for key in sorted(out) if any(out[key])]
        exact_zero = not nonzero
        terms = [{'label': labels[index],
                  'integer_source_scale': scales[index],
                  'coefficient': [coefficient.numerator, coefficient.denominator]}
                 for index, coefficient in zip(indices, coefficients) if coefficient]
    output = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-k6-84-screen-v1',
        'passed': True, 'upto_copy': args.upto,
        'target_keys': 96, 'column_labels': labels,
        'source_scales': scales,
        'ranks_image_augmented': ranks,
        'exact_holdout_zero': exact_zero,
        'terms': terms,
        'common_integer_multiplier': common,
        'nonzero_residual_keys': len(nonzero) if common is not None else None,
        'first_nonzero': nonzero[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Only the specified old k6 84p/84n copies on the 96 fresh s2 grade-five holdout keys. Lower-grade guards, other selected rows and full target remain open.',
    }
    path = BASE / f'coupled_vector_320_t4_s2_fresh_grade5_k6_84_upto{args.upto}_screen_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)),
                      'sha256': sha(path), 'ranks': ranks,
                      'exact_zero': exact_zero, 'terms': len(terms)}))


if __name__ == '__main__':
    main()
