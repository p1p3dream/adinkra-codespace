#!/usr/bin/env python3
"""Normalize the fixed-null cubic source and bound the fourth edge coefficient."""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
THIRD = BASE/'coupled_vector_320_theta2_third_old_theta8_selected_exact_v1.json'
FULL = BASE/'coupled_vector_320_theta2_third_full_forward_v1.json'
OLD = BASE/'theta10_full_character_independent_audit.json'
VECTOR = BASE/'coupled_vector_320_theta10_character_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_preflight_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    third, full, old, vector = (json.loads(path.read_text())
                                for path in (THIRD, FULL, OLD, VECTOR))
    assert all(x['passed'] for x in (third, full, old, vector))
    assert full['third_correction_terms'] == 13 and full['nonzero_full_residual_keys'] == 0
    terms = []
    for _, k, branch, copy, numerator, denominator, _ in third['nonzero_old_theta8_correction_terms']:
        assert 105 % denominator == 0
        terms.append([k, branch, copy, numerator*(105//denominator)])
    assert len(terms) == 13
    grades = Counter(item[0] for item in terms)
    assert grades == {0: 1, 1: 7, 2: 5}
    g, c, _ = scalar.frame()
    momentum = c@g[1]
    entries = [(beta, rho) for beta in range(32) for rho in range(32)
               if momentum[beta, rho]]
    assert len(entries) == 16
    assert {rho for _, rho in entries} == set(range(16, 32))
    target_grades = sorted(grades)
    correction_grades = [0, 1, 2, 3]
    capacities = []
    for k in correction_grades:
        a = old['theta10_source_by_radical_degree'][str(k)]['physical_total']
        b = vector['theta10_vector_by_radical_degree'][k]['physical_channels']
        capacities.append({'source_radical_grade': k, 'old_channels': a,
                           'vector_channels': b, 'combined_channels': a+b})
    targets = {str(k): old['theta9_target_by_radical_degree'][str(k)]['W320_singlets']
               for k in target_grades}
    report = {'schema': 'coupled-vector-320-t4-s0-preflight-v1',
              'passed': True, 'coefficient': 't^4 s^0',
              'fixed_cubic_source_normalization': '105 times the theta-eight coefficient list in the certified fixed-null third-order replay',
              'source_theta_degree': 8, 'source_terms': terms,
              'source_terms_by_radical_grade': dict(sorted(grades.items())),
              'momentum_nonzero_entries': len(entries),
              'momentum_inserted_spinor_labels': list(range(16, 32)),
              'possible_defect_target_grades': target_grades,
              'candidate_correction_source_grades': correction_grades,
              'target_invariant_capacity_by_grade': targets,
              'target_invariant_capacity': sum(targets.values()),
              'correction_invariant_capacity_by_grade': capacities,
              'correction_invariant_capacity': sum(x['combined_channels'] for x in capacities),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (THIRD, FULL, OLD, VECTOR,
                                        Path(scalar.__file__), Path(__file__))},
              'boundary': 'Normalized source and literal support/character preflight only. Target and source dimensions are not mixed-map ranks; the t4 s0 defect and correction are not yet calculated.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'source_terms': len(terms),
                      'source_grades': dict(sorted(grades.items())),
                      'target_capacity': report['target_invariant_capacity'],
                      'source_capacity': report['correction_invariant_capacity']},
                     sort_keys=True))


if __name__ == '__main__':
    main()
