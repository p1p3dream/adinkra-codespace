#!/usr/bin/env python3
"""Check the s3 96-row k5 fit on the earlier eight new witnesses."""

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
RESIDUAL = BASE / 'coupled_vector_320_t4_s3_grade34_full_selected_candidate_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s3_reused96_k5_fit_first8_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    fit = json.loads(FIT.read_text())
    residual = json.loads(RESIDUAL.read_text())
    assert fit['passed'] and fit['exact_zero'] and fit['nonzero_terms'] == 52
    assert residual['passed'] and not residual['exact_zero']
    baseline = {tuple(row[:3]): tuple(row[3:]) for row in residual['first_nonzero']}
    assert len(baseline) == 8
    terms = {term['label']: term for term in fit['terms']}
    common = lcm(*(Fraction(*term['integer_scaled_image_coefficient']).denominator
                   for term in terms.values()))
    output = defaultdict(lambda: [0, 0])
    seen = set()
    bindings = {Path(__file__), FIT, RESIDUAL}
    for branch in ('36', '126'):
        for path in sorted(BASE.glob(
                f'coupled_vector_320_t4_s3_first8_old_k5_{branch}_*_v1.json')):
            receipt = json.loads(path.read_text())
            assert receipt['passed'] and receipt['branch'] == branch
            assert receipt['target_keys'] == 8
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
                    assert key in baseline
                    slot = output[key]
                    slot[0] += multiplier * re
                    slot[1] += multiplier * im
    assert seen == set(terms)
    for key, pair in baseline.items():
        slot = output[key]
        slot[0] += common * pair[0]
        slot[1] += common * pair[1]
    nonzero = [[*key, *pair] for key, pair in sorted(output.items()) if any(pair)]
    report = {
        'schema': 'coupled-vector-320-t4-s3-reused96-k5-fit-first8-v1',
        'passed': True,
        'exact_zero': not nonzero,
        'fit_terms': len(terms),
        'target_keys': len(baseline),
        'integer_image_multiplier': common,
        'nonzero_target_keys': len(nonzero),
        'first_nonzero': nonzero[:8],
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': ('Eight-row independent holdout for the particular s3 '
                     '96-row k5 fit. No complete selected or full-target '
                     'correction, source constraint or irreducibility claim.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'exact_zero': not nonzero, 'nonzero': len(nonzero)}))


if __name__ == '__main__':
    main()
