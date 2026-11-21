#!/usr/bin/env python3
"""Exact prior-guard replay of the s3 96-row k5 fit."""

import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FIT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_exact_v1.json'
JOINT = BASE / 'coupled_vector_320_t4_s3_joint192_old_k5_screen_v1.json'
GUARD = BASE / 'coupled_vector_320_t4_s3_prior_guard96_manifest_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_fit_guard96_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    joint = json.loads(JOINT.read_text())
    guard = json.loads(GUARD.read_text())
    assert fit['passed'] and fit['exact_zero']
    assert joint['passed'] and joint['guard_keys'] == joint['residual_keys'] == 96
    assert all(rank['image'] == rank['augmented'] == 52
               for rank in joint['ranks'].values())
    assert guard['passed'] and guard['target_keys'] == 96
    keys = {tuple(key) for key in guard['keys']}
    assert len(keys) == 96
    terms = {term['label']: term for term in fit['terms']}
    assert len(terms) == 52
    common = lcm(*(Fraction(*term['integer_scaled_image_coefficient']).denominator
                   for term in terms.values()))
    output = defaultdict(lambda: [0, 0])
    seen = set()
    bindings = {Path(__file__), FIT, JOINT, GUARD}
    for branch in ('36', '126'):
        for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s3_prior_guard96_old_k5_{branch}_*_v1.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['target_keys'] == 96
            payload = ROOT / receipt['payload']
            assert sha(payload) == receipt['payload_sha256']
            bindings.update((path, payload))
            with gzip.open(payload, 'rt') as handle:
                items = json.load(handle)['columns']
            for item in items:
                label = f'old_k5_{branch}_copy{item["copy"]}'
                if label not in terms:
                    continue
                assert label not in seen
                seen.add(label)
                term = terms[label]
                assert item['integer_source_scale'] == term['integer_source_scale']
                coefficient = Fraction(*term['integer_scaled_image_coefficient'])
                multiplier = coefficient.numerator * (common // coefficient.denominator)
                for a, alpha, mask, re, im in item['rows']:
                    key = (a, alpha, mask)
                    assert key in keys
                    slot = output[key]
                    slot[0] += multiplier * re
                    slot[1] += multiplier * im
    assert seen == set(terms)
    nonzero = [[*key, *pair] for key, pair in sorted(output.items()) if any(pair)]
    report = {
        'schema': 'coupled-vector-320-t4-s3-reused96-k5-fit-guard96-v1',
        'passed': True,
        'exact_zero': not nonzero,
        'fit_terms': len(terms),
        'integer_image_multiplier': common,
        'guard_keys': len(keys),
        'visited_guard_keys': len(output),
        'nonzero_guard_keys': len(nonzero),
        'first_nonzero': nonzero[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Exact prior-guard check on 96 selected grade-four keys '
                     'for the particular 52-term s3 holdout fit. The complete '
                     'prior guard, other selected rows, full targets, source '
                     'constraints and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not nonzero, 'nonzero': len(nonzero)}))


if __name__ == '__main__':
    main()
