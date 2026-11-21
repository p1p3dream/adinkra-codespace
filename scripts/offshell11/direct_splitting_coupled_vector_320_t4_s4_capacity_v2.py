#!/usr/bin/env python3
"""Correct pure-transverse fourth support using the literal opposite-null momentum."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'theta10_full_character_independent_audit.json'
VECTOR = BASE/'coupled_vector_320_theta10_character_v1.json'
SOURCE = BASE/'coupled_vector_320_t4_s4_source_manifest_v1.json'
GRADE6 = BASE/'coupled_vector_320_t4_s4_grade6_defect_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_capacity_v2.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    vector = json.loads(VECTOR.read_text())
    source = json.loads(SOURCE.read_text())
    grade6 = json.loads(GRADE6.read_text())
    assert all(x['passed'] for x in (old, vector, source, grade6))
    g, c, _ = scalar.frame()
    momentum = c@g[6]
    entries = [(beta, rho) for beta in range(32) for rho in range(32)
               if momentum[beta, rho]]
    assert len(entries) == 16
    assert {beta for beta, _ in entries} == set(range(16))
    assert {rho for _, rho in entries} == set(range(16))
    source_grades = {int(k) for k in source['terms_by_radical_grade']}
    assert source_grades == {6, 7}
    target_grades = sorted(k+1 for k in source_grades)
    assert target_grades == [7, 8]
    direct_correction_grades = [7, 8, 9]
    channels = []
    for k in direct_correction_grades:
        old_count = old['theta10_source_by_radical_degree'][str(k)]['physical_total']
        vector_count = vector['theta10_vector_by_radical_degree'][k]['physical_channels']
        channels.append({'radical_grade': k, 'old_invariant_channels': old_count,
                         'vector_invariant_channels': vector_count,
                         'combined_invariant_channels': old_count+vector_count})
    targets = {str(k): old['theta9_target_by_radical_degree'][str(k)]['W320_singlets']
               for k in target_grades}
    assert sum(x['combined_invariant_channels'] for x in channels) == 161
    assert sum(targets.values()) == 88
    report = {'schema': 'coupled-vector-320-t4-s4-capacity-v2',
              'passed': True,
              'opposite_null_momentum_nonzero_entries': len(entries),
              'opposite_null_momentum_source_spinor_labels': list(range(16)),
              'cubic_source_radical_grades': sorted(source_grades),
              'fourth_defect_radical_grades': target_grades,
              'direct_theta10_correction_source_grades': direct_correction_grades,
              'fixed_null_invariant_target_capacity_by_grade': targets,
              'fixed_null_invariant_target_capacity': sum(targets.values()),
              'direct_invariant_source_capacity_by_grade': channels,
              'direct_invariant_source_capacity': sum(x['combined_invariant_channels'] for x in channels),
              'grade6_full_defect_zero_receipt': str(GRADE6.relative_to(ROOT)),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in (OLD, VECTOR, SOURCE, GRADE6,
                                        Path(scalar.__file__), Path(__file__))},
              'boundary': 'Corrected literal support and fixed-null character capacity only. The transverse family breaks Spin9; these are not mixed-map ranks, full correction inventory, or solvability statements. Adjacent-grade correction spill can require other source grades.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'target_grades': target_grades,
                      'target_capacity': report['fixed_null_invariant_target_capacity'],
                      'source_capacity': report['direct_invariant_source_capacity']}))


if __name__ == '__main__':
    main()
