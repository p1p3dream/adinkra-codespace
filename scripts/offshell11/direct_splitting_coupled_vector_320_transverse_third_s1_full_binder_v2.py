#!/usr/bin/env python3
"""Bind all radical-grade full-coordinate checks of the fixed t^3 s^1 coefficient."""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_transverse_third_s1_full_binder_v2.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(name):
    path = BASE/name
    item = json.loads(path.read_text())
    assert item['passed']
    return path,item

def main():
    assert not OUT.exists()
    base_names = ['coupled_vector_320_transverse_third_s1_full_grade0_v1_provenance_v2.json',
                  'coupled_vector_320_transverse_third_s1_full_grade1_v1_provenance_v2.json',
                  'coupled_vector_320_transverse_third_s1_full_grade2_v1.json',
                  'coupled_vector_320_transverse_third_s1_full_grade3_spill_v2.json']
    delta_names = [f'coupled_vector_320_transverse_third_s1_vector_delta_full_grade{g}_v1.json'
                   for g in (3,4,5)]
    base = [read(name) for name in base_names]
    delta = [read(name) for name in delta_names]
    assert all(item['nonzero_full_residual_keys']==0 for _,item in base+delta)
    assert [item['radical_grade'] for _,item in base]==[0,1,2,3]
    assert [item['radical_grade'] for _,item in delta]==[3,4,5]
    selected_path,selected = read('coupled_vector_320_transverse_third_s1_old_plus_vector9_k4scalar_selected_screen_v1.json')
    old_path,old_delta = read('coupled_vector_320_transverse_third_s1_grade45_joint_delta_v1.json')
    vector_path,vector_delta = read('coupled_vector_320_transverse_third_s1_grade345_vector_joint_exact_v1.json')
    old_grade5_path,old_grade5 = read('coupled_vector_320_transverse_third_s1_grade5_delta_full_v1.json')
    assert old_grade5['nonzero_full_grade5_residual_keys']==0
    assert old_delta['exact_sample_passed'] and vector_delta['exact_sample_residual_keys']==0
    source_grades = Counter(term['label'][1] for term in selected['terms'])
    assert max(source_grades)==5
    theta6_path = BASE/'theta6_image.json'
    theta6_labels = json.loads(theta6_path.read_text())['source_channel_labels']
    defect_paths = [BASE/'coupled_vector_320_theta2_second_selected_exact_v1.json',
                    BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json']
    defect_grades = Counter()
    for path in defect_paths:
        item = json.loads(path.read_text())
        assert item['passed']
        defect_grades.update(theta6_labels[index][1]
                             for index,_,_ in item['nonzero_old_fourform_theta6_terms'])
    assert max(defect_grades)==4
    assert all(term[0]==5 for term in old_delta['exact_terms'])
    assert all(term[1] in (4,5) for term in vector_delta['exact_terms'])
    assert all(item['delta_denominator_scale']==1 for _,item in delta)
    grade4_prior = BASE/'coupled_vector_320_transverse_third_s1_full_grade4_with_delta_spill_v3.json'
    grade4_prior_item = json.loads(grade4_prior.read_text())
    assert not grade4_prior_item['passed'] and grade4_prior_item['nonzero_full_residual_keys']==1634432
    assert delta[1][1]['baseline_integer_scale']==grade4_prior_item['integer_scale_relative_to_selected_defect']
    assert str(grade4_prior.relative_to(ROOT)) in delta[1][1]['bindings']
    assert str(old_grade5_path.relative_to(ROOT)) in delta[2][1]['bindings']
    archived = ROOT/'scripts/offshell11/provenance_snapshots/full_grade_89b48f48.py'
    archived_matches = []
    for path,item in base+delta+[(old_grade5_path,old_grade5),
                                  (grade4_prior,grade4_prior_item),
                                  (selected_path,selected),
                                  (old_path,old_delta),
                                  (vector_path,vector_delta)]:
        for relative,digest in item['bindings'].items():
            if sha(ROOT/relative)!=digest:
                assert relative=='scripts/offshell11/direct_splitting_coupled_vector_320_transverse_third_full_grade_v1.py'
                assert sha(archived)==digest,(path,relative)
                archived_matches.append(path.name)
    paths = [path for path,_ in base+delta]
    paths += [selected_path,old_path,vector_path,old_grade5_path,grade4_prior,
              theta6_path,*defect_paths,
              archived,Path(__file__)]
    report = {'schema':'coupled-vector-320-transverse-third-s1-full-binder-v2',
              'passed':True,'radical_grade_coverage':[0,1,2,3,4,5],
              'full_nonzero_residual_keys_by_grade':{str(g):0 for g in range(6)},
              'original_correction_source_grades':dict(source_grades),
              'fixed_defect_source_grades_before_momentum':dict(defect_grades),
              'old_grade45_delta_terms':len(old_delta['exact_terms']),
              'vector_joint_delta_terms':len(vector_delta['exact_terms']),
              'vector_joint_delta_kinds':dict(Counter(term[0] for term in vector_delta['exact_terms'])),
              'archived_script_binding_used_by':archived_matches,
              'new_delta_forward_records_by_grade':{str(item['radical_grade']):item['records']['forward']
                                                     for _,item in delta},
              'bindings':{str(p.relative_to(ROOT)):sha(p) for p in paths},
              'scope':'Complete t^3 s^1 coefficient of the fixed coupled P320 D A4 construction at p=t(v1+s w1). This does not establish the remaining t^3 s^2 coefficient, higher orders, source constraints, physical image, gauge quotient or irreducibility.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':True,
                      'grade_coverage':report['radical_grade_coverage']}))

if __name__=='__main__':
    main()
