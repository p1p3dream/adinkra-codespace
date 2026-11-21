#!/usr/bin/env python3
"""Bind full radical-grade checks of the fixed t^3 s^2 coefficient."""
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_transverse_third_s2_full_binder_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(name):
    path = BASE/name
    item = json.loads(path.read_text())
    assert item['passed'],path
    return path,item

def main():
    assert not OUT.exists()
    lower_path,lower = read('coupled_vector_320_transverse_third_s2_grade12_second_delta_full_v1.json')
    assert lower['nonzero_full_residual_keys_by_grade']=={'1':0,'2':0}
    changed = [read(f'coupled_vector_320_transverse_third_s2_vector_delta_full_grade{g}_v1.json')
               for g in (2,3,4)]
    assert [item['radical_grade'] for _,item in changed]==[2,3,4]
    assert all(item['nonzero_full_residual_keys']==0 and item['delta_denominator_scale']==4
               for _,item in changed)
    high = [read('coupled_vector_320_transverse_third_s2_full_grade5_spill_v2.json'),
            read('coupled_vector_320_transverse_third_s2_full_grade6_v1_provenance_v2.json')]
    assert [item['radical_grade'] for _,item in high]==[5,6]
    assert all(item['nonzero_full_residual_keys']==0 for _,item in high)
    selected_path,selected = read('coupled_vector_320_transverse_third_s2_old_plus_vector9_k4scalar_selected_screen_v1.json')
    first_path,first = read('coupled_vector_320_transverse_third_s2_grade23_joint_delta_v1.json')
    second_path,second = read('coupled_vector_320_transverse_third_s2_grade123_joint_old_screen_v1.json')
    vector_path,vector = read('coupled_vector_320_transverse_third_s2_grade234_vector_joint_exact_v1.json')
    prior_path = BASE/'coupled_vector_320_transverse_third_s2_full_grade3_with_two_deltas_spill_v4.json'
    prior = json.loads(prior_path.read_text())
    assert not prior['passed'] and prior['nonzero_full_residual_keys']==1634432
    assert changed[1][1]['baseline_integer_scale']==prior['integer_scale_relative_to_selected_defect']
    assert str(prior_path.relative_to(ROOT)) in changed[1][1]['bindings']
    assert all(term[0] in (2,3) for term in first['exact_terms'])
    assert all(term[0] in (2,3) for term in second['exact_terms'])
    assert all(term[1] in (3,4) for term in vector['exact_terms'])
    correction_grades = Counter(term['label'][1] for term in selected['terms'])
    correction_grades.update(term[0] for term in first['exact_terms'])
    correction_grades.update(term[0] for term in second['exact_terms'])
    correction_grades.update(term[1] for term in vector['exact_terms'])
    assert min(correction_grades)==2 and max(correction_grades)==5
    theta6_path = BASE/'theta6_image.json'
    labels = json.loads(theta6_path.read_text())['source_channel_labels']
    defect_paths = [BASE/'coupled_vector_320_transverse_mixed_second_exact_v1.json',
                    BASE/'coupled_vector_320_transverse_pure_second_exact_v1.json']
    defect_grades = Counter()
    for path in defect_paths:
        item = json.loads(path.read_text())
        assert item['passed']
        defect_grades.update(labels[index][1]
                             for index,_,_ in item['nonzero_old_fourform_theta6_terms'])
    assert min(defect_grades)==2 and max(defect_grades)==5
    archived = ROOT/'scripts/offshell11/provenance_snapshots/full_grade_89b48f48.py'
    receipt_items = [(lower_path,lower),*changed,*high,
                     (selected_path,selected),(first_path,first),
                     (second_path,second),(vector_path,vector),(prior_path,prior)]
    archived_matches = []
    for path,item in receipt_items:
        for relative,digest in item['bindings'].items():
            if sha(ROOT/relative)!=digest:
                assert relative=='scripts/offshell11/direct_splitting_coupled_vector_320_transverse_third_full_grade_v1.py'
                assert sha(archived)==digest,(path,relative)
                archived_matches.append(path.name)
    paths = [path for path,_ in receipt_items]+[theta6_path,*defect_paths,archived,Path(__file__)]
    report = {'schema':'coupled-vector-320-transverse-third-s2-full-binder-v1',
              'passed':True,'radical_grade_coverage':[1,2,3,4,5,6],
              'full_nonzero_residual_keys_by_grade':{str(g):0 for g in range(1,7)},
              'fixed_defect_source_grades_before_momentum':dict(defect_grades),
              'correction_source_grades':dict(correction_grades),
              'first_old_delta_terms':len(first['exact_terms']),
              'second_old_delta_terms':len(second['exact_terms']),
              'vector_joint_delta_terms':len(vector['exact_terms']),
              'new_delta_forward_records_by_grade':{str(item['radical_grade']):item['records']['forward']
                                                     for _,item in changed},
              'archived_script_binding_used_by':archived_matches,
              'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
              'scope':'Complete t^3 s^2 coefficient of the fixed coupled P320 D A4 construction at p=t(v1+s w1). This does not establish higher orders, source constraints, physical image, gauge quotient or irreducibility.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':True,
                      'grade_coverage':report['radical_grade_coverage']}))

if __name__=='__main__':
    main()
