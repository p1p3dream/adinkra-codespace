#!/usr/bin/env python3
"""Character and source-support preflight for the pure s^4 fourth-order coefficient."""
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'theta10_full_character_independent_audit.json'
VECTOR = BASE/'coupled_vector_320_theta10_character_v1.json'
S3 = BASE/'coupled_vector_320_transverse_third_s3_old_exact_v1.json'
S3_DELTA = BASE/'coupled_vector_320_transverse_third_s3_spill_exact_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_capacity_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    vector = json.loads(VECTOR.read_text())
    s3 = json.loads(S3.read_text())
    delta = json.loads(S3_DELTA.read_text())
    assert all(x['passed'] for x in (old,vector,s3,delta))
    grades = Counter(x[1] for x in s3['nonzero_old_theta8_correction_terms'])
    grades.update(x[1] for x in delta['nonzero_old_theta8_delta_terms'])
    assert set(grades)=={6,7}
    target_grades = sorted(set(grades)|{k+1 for k in grades})
    assert target_grades==[6,7,8]
    possible_source_grades = list(range(min(target_grades),max(target_grades)+2))
    assert possible_source_grades==[6,7,8,9]
    channels = []
    for k in possible_source_grades:
        old_count = old['theta10_source_by_radical_degree'][str(k)]['physical_total']
        vector_count = vector['theta10_vector_by_radical_degree'][k]['physical_channels']
        channels.append({'radical_grade':k,'old_invariant_channels':old_count,
                         'vector_invariant_channels':vector_count,
                         'combined_invariant_channels':old_count+vector_count})
    targets = {str(k):old['theta9_target_by_radical_degree'][str(k)]['W320_singlets']
               for k in target_grades}
    report = {'schema':'coupled-vector-320-t4-s4-capacity-v1','passed':True,
              's3_old_correction_source_grades':dict(grades),
              'potential_fourth_defect_target_grades':target_grades,
              'potential_theta10_correction_source_grades':possible_source_grades,
              'invariant_source_capacity_by_grade':channels,
              'total_invariant_source_capacity':sum(x['combined_invariant_channels'] for x in channels),
              'fixed_null_invariant_target_capacity_by_grade':targets,
              'fixed_null_invariant_target_capacity':sum(targets.values()),
              'bindings':{str(p.relative_to(ROOT)):sha(p)
                          for p in (OLD,VECTOR,S3,S3_DELTA,Path(__file__))},
              'boundary':'Necessary support and Spin9 character capacities only. The s^4 momentum direction w1 is transverse and breaks the fixed-null Spin9 symmetry; these counts are not a complete mixed operator inventory or fourth-order solvability test.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'source_capacity':report['total_invariant_source_capacity'],
                      'target_capacity':report['fixed_null_invariant_target_capacity']}))

if __name__=='__main__':
    main()
