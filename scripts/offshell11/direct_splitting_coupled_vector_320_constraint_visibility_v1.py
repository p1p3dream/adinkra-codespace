#!/usr/bin/env python3
"""Weighted-degree lower bound for old constraints on the theta2 ladder."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROOF = ROOT / 'docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md'
BRIDGE = ROOT / 'docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md'
OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_constraint_visibility_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_bound(weight, k, m):
    assert (weight-m) % 2 == 0
    explicit_p = (weight-m)//2
    theta_degree = 2+2*k
    required_raises = max(0, (m-theta_degree+1)//2)
    return k+explicit_p+required_raises


def main():
    assert not OUT.exists()
    assert 'weighted degree 48' in PROOF.read_text()
    assert 'degree30 M_sigma' in BRIDGE.read_text()
    entries = {}
    for name, weight in (('M_sigma', 30), ('N_old', 48)):
        per_source = {}
        for k in range(16):
            values = [lower_bound(weight, k, m)
                      for m in range(0, weight+1, 2)]
            per_source[str(k)] = min(values)
        bound = weight//2-1
        assert all(value >= bound for value in per_source.values())
        entries[name] = {'weighted_degree': weight,
                         'first_possible_total_t_power': bound,
                         'source_ladder_k0_to_k15_minimums': per_source}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-constraint-visibility-v1',
        'passed': True,
        'source_ladder': 'sum_k t^k a_k, theta-degree(a_k)=2+2k',
        'momentum_scaling': 'p=t p0, D=partial_theta+t B(p0)theta',
        'operator_monomial': 'D^m p^q with weighted degree w=m+2q',
        'proof': ('For a term starting at theta degree d=2+2k, r raising '
                  'D pieces give final degree d+2r-m, so a nonzero term '
                  'requires r>=max(0,(m-d)/2). Its t exponent is k+q+r '
                  'and is therefore at least w/2-1.'),
        'old_constraint_visibility': entries,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (PROOF, BRIDGE, Path(__file__))},
        'boundary': ('A necessary lower bound on when old constraints can '
                     'first act on this formal theta ladder, not an '
                     'evaluation of M_sigma or N_old. The new vector '
                     'parent needs its own source typing.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'first_possible_t_power': {k: v['first_possible_total_t_power']
                                                 for k, v in entries.items()}}))


if __name__ == '__main__':
    main()
