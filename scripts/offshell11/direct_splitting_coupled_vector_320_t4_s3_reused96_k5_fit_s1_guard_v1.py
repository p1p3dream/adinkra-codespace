#!/usr/bin/env python3
"""Check whether the s3 96-row k5 fit preserves the archived grade-four guard."""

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
SCREEN = BASE / 'coupled_vector_320_t4_s3_on_s1_channel_screen_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_fit_s1_guard_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    screen = json.loads(SCREEN.read_text())
    assert fit['passed'] and fit['exact_zero'] and fit['target_keys'] == 96
    assert screen['passed'] and screen['tested_projection_zero']
    assert fit['nonzero_terms'] == 52
    terms = [(term['label'], Fraction(*term['integer_scaled_image_coefficient']),
              term['integer_source_scale']) for term in fit['terms']]
    common = lcm(*(coefficient.denominator for _, coefficient, _ in terms))
    output = defaultdict(lambda: [0, 0])
    bindings = {Path(__file__), FIT, SCREEN}
    stats = []
    for label, coefficient, scale in terms:
        assert label.startswith('old_k5_')
        _, k, branch, copy_text = label.split('_')
        assert k == 'k5'
        copy = int(copy_text.removeprefix('copy'))
        path = BASE / f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['integer_source_scale'] == scale
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        multiplier = coefficient.numerator * (common // coefficient.denominator)
        for a, alpha, mask, re, im in rows:
            slot = output[a, alpha, mask]
            slot[0] += multiplier * re
            slot[1] += multiplier * im
        stats.append({'label': label, 'target_rows': len(rows),
                      'integer_source_scale': scale})
    nonzero = [[*key, *pair] for key, pair in sorted(output.items()) if any(pair)]
    report = {
        'schema': 'coupled-vector-320-t4-s3-reused96-k5-fit-s1-guard-v1',
        'passed': True,
        'exact_zero_on_prior_guard': not nonzero,
        'terms': len(terms),
        'integer_image_multiplier': common,
        'target_keys_visited': len(output),
        'nonzero_target_keys': len(nonzero),
        'first_nonzero': nonzero[:8],
        'groups': stats,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Checks the particular 96-row s3 k5 fit against the '
                     'archived s1 selected grade-four image support only. '
                     'Other k5 fits, complete selected and full targets, '
                     'source constraints and irreducibility remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not nonzero,
                      'nonzero_target_keys': len(nonzero)}))


if __name__ == '__main__':
    main()
