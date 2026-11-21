#!/usr/bin/env python3
"""Weighted-degree visibility bound for Fhat after L330 on the theta2 ladder."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEGREES = ROOT / 'docs/constrained-construction-global-superspin-origin-presentation-prerequisite-20260913.md'
SYMBOL = ROOT / 'results/direct_splitting_fourform330_d1_20261031/null320_lowtype.json'
OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_visibility_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    assert 'deg Fhat120=32' in DEGREES.read_text()
    source = json.loads(SYMBOL.read_text())
    assert source['passed'] and source['kernel_L330_values'][0] == [2112, 0]
    weighted_degree = 32
    # L330 has two D factors. Starting from t^k theta^(2+2k), each
    # raising choice adds one t and two output theta degrees relative to
    # the all-lowering term. Thus every output term has t^n theta^(2n).
    input_grades = [(n, 2*n) for n in range(17)]
    minimums = {}
    for n, theta_degree in input_grades:
        values = []
        for m in range(0, weighted_degree+1, 2):
            explicit_p = (weighted_degree-m)//2
            required_raises = max(0, (m-theta_degree+1)//2)
            values.append(n+explicit_p+required_raises)
        minimums[str(n)] = min(values)
    assert all(value >= 16 for value in minimums.values())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-fhat-visibility-v1',
        'passed': True,
        'scalar_input_ladder': 'L330(U4) has terms t^n theta^(2n) for theta2-leading U4',
        'fhat_weighted_degree': weighted_degree,
        'first_possible_total_t_power': 16,
        'per_input_grade_minimums': minimums,
        'raw_L330_leading_scalar': [2112, 0],
        'proof': ('For D^m p^q of weight m+2q=32 acting on t^n theta^(2n), '
                  'r raising D pieces require 2n+2r-m>=0. The total t '
                  'power n+q+r is at least 16.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (DEGREES, SYMBOL, Path(__file__))},
        'boundary': ('Necessary visibility bound only. It does not compute '
                     'the t^16 coefficient, the intrinsic s-adic scalar '
                     'lattice, or source/gauge constraints. A raw L330 '
                     'scalar at t^0 is not itself a physical Fhat image.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'first_possible_t_power': 16}))


if __name__ == '__main__':
    main()
