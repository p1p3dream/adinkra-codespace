#!/usr/bin/env python3
"""Exact grade-four guard for the first 96-row grade-five k5/k6 fit."""

import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FIT = BASE / ('coupled_vector_320_t4_s2_fresh_grade5_k56_combined_369_84p17_84n13_'
              '1265_k53624_k51266_k5v1_screen_v1_exact_gate_v1.json')
GRADE4 = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_fresh_grade5_fit_grade4_guard_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed'] and receipt['target_keys'] == 96
    payload = ROOT / receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)['columns']


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    assert fit['passed'] and fit['mode'] == 'exact_fit' and fit['exact_zero']
    guard = json.loads(GRADE4.read_text())
    assert guard['passed'] and len(guard['residual_rows']) == 96
    keys = {tuple(row[:3]) for row in guard['residual_rows']}
    assert len(keys) == 96
    needed = {term['label']: term for term in fit['terms']
              if term['label'].startswith(('old_k5_', 'vector_k5_'))}
    assert needed
    images = {}
    bindings = {Path(__file__), FIT, GRADE4}
    stem = 'coupled_vector_320_t4_s2_grade4_holdout_old_k5_'
    for branch, groups in (
        ('36', ((0, 1), (1, 4), (4, 8), (8, 12), (12, 16),
                (16, 20), (20, 24))),
        ('126', ((0, 1), (1, 3), (3, 6))),
    ):
        for start, stop in groups:
            path = BASE / f'{stem}{branch}_{start}_{stop}_v1.json'
            for item in load(path, bindings):
                label = f'old_k5_{branch}_copy{item["copy"]}'
                if label in needed:
                    assert label not in images
                    images[label] = item
    vector_path = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_vector9_k5_v1.json'
    for item in load(vector_path, bindings):
        label = f'vector_k5_vector9_copy{item["copy"]}'
        if label in needed:
            assert label not in images
            images[label] = item
    assert set(images) == set(needed)
    for label, item in images.items():
        assert item['integer_source_scale'] == needed[label]['source_scale'], label
    common = lcm(*(Fraction(*term['coefficient']).denominator
                   for term in needed.values()))
    out = defaultdict(lambda: [0, 0])
    for label, term in needed.items():
        coefficient = Fraction(*term['coefficient'])
        factor = coefficient.numerator * (common // coefficient.denominator)
        for row in images[label]['rows']:
            key = tuple(row[:3])
            assert key in keys
            slot = out[key]
            slot[0] += factor * row[3]
            slot[1] += factor * row[4]
    nonzero = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    report = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-fit-grade4-guard-v1',
        'passed': True,
        'fit': str(FIT.relative_to(ROOT)),
        'k5_terms': len(needed),
        'grade4_guard_keys': len(keys),
        'common_integer_multiplier': common,
        'nonzero_guard_keys': len(nonzero),
        'first_nonzero': nonzero[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Tests only the added k5 terms of the fixed 96-row grade-five '
                     'fit on the prior 96-row grade-four holdout. K6 source radical '
                     'degree six cannot reach grade four by one spinor derivative. '
                     'No all-selected or full-target conclusion.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'k5_terms': len(needed), 'nonzero_guard_keys': len(nonzero)}),
          flush=True)


if __name__ == '__main__':
    main()
