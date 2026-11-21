#!/usr/bin/env python3
"""Normalize the certified pure-cubic source for the next pure-transverse defect."""

import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
INITIAL = BASE/'coupled_vector_320_transverse_third_s3_old_exact_v1.json'
DELTA = BASE/'coupled_vector_320_transverse_third_s3_spill_exact_v1.json'
FULL = BASE/'coupled_vector_320_transverse_third_s3_delta_full_forward_v1.json'
BINDER = BASE/'coupled_vector_320_transverse_third_s3_binder_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_source_manifest_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    initial = json.loads(INITIAL.read_text())
    delta = json.loads(DELTA.read_text())
    full = json.loads(FULL.read_text())
    binder = json.loads(BINDER.read_text())
    assert all(x['passed'] for x in (initial, delta, full, binder))
    assert full['nonzero_full_residual_keys'] == 0
    assert full['additional_integer_scale'] == 60
    assert binder['bindings'][str(FULL.relative_to(ROOT))] == sha(FULL)

    coefficients = defaultdict(Fraction)
    for _, k, branch, copy, numerator, denominator in initial['nonzero_old_theta8_correction_terms']:
        coefficients[k, branch, copy] += 8*Fraction(numerator, denominator)
    for _, k, branch, copy, numerator, denominator in delta['nonzero_old_theta8_delta_terms']:
        coefficients[k, branch, copy] += Fraction(numerator, denominator)
    assert all(value for value in coefficients.values())
    assert set(k for k, _, _ in coefficients) == {6, 7}
    assert all((60*value).denominator == 1 for value in coefficients.values())
    by_grade = Counter(k for k, _, _ in coefficients)
    assert by_grade == {6: 8, 7: 7}
    report = {
        'schema': 'coupled-vector-320-t4-s4-source-manifest-v1',
        'passed': True,
        'normalization': 'The original cubic D0 terms have factor 8*c_initial at common integer scale 8*165*5760. The later full-spill repair has factor c_delta. The cubic replay multiplies both by 60. Thus source coefficients below are 8*c_initial+c_delta; multiply by 60 for exact integer action.',
        'source_theta_degree': 8,
        'terms': [[k, branch, copy, value.numerator, value.denominator]
                  for (k, branch, copy), value in sorted(coefficients.items())],
        'terms_by_radical_grade': dict(sorted(by_grade.items())),
        'total_terms': len(coefficients),
        'common_integer_scale': 60,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (INITIAL, DELTA, FULL, BINDER, Path(__file__))},
        'boundary': 'This is a normalized cubic correction source, not a fourth-order defect or correction solve.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'terms': len(coefficients),
                      'grades': dict(sorted(by_grade.items()))}))


if __name__ == '__main__':
    main()
