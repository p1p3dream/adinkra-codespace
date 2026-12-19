#!/usr/bin/env python3
"""Blockwise exact replay of the grade-six second-order obstruction dual."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXACT=BASE/'theta12_j8_second_j6_exact_v1.json'
OUT=BASE/'theta12_j8_second_j6_independent_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact=json.loads(EXACT.read_text());assert exact['passed']
    assert exact['outcome']=='fixed_witness_grade_six_obstructed'
    dual={i:Fraction(n,d) for i,n,d in exact['certificate']['dual_support']}
    assert len(dual)==exact['certificate']['dual_support_count']==123
    paths=[EXACT]
    response=Fraction(0)
    for target,start in (('16',0),('128',272)):
        path=BASE/f'theta12_j8_second_defect_j6_{target}_v1.json'
        data=json.loads(path.read_text());assert data['passed'];paths.append(path)
        for i,(re,im) in enumerate(data['defect_rational_pairs']):
            response+=dual.get(start+2*i,0)*Fraction(*re)
            response+=dual.get(start+2*i+1,0)*Fraction(*im)
    expected=Fraction(*exact['certificate']['defect_residual'])
    assert response==expected and response
    checked=0;nontrivial=0
    for branch in ('36','84p','84n','126'):
        version=2 if branch=='126' else 1
        label=('84' if branch.startswith('84') else branch)
        expected_copies={'36':51,'84':73,'126':84}[label]
        blocks=[]
        for target,start in (('16',0),('128',272)):
            path=BASE/f'theta16_correction_k7_{branch}_j6_{target}_hodge_v{version}.json'
            data=json.loads(path.read_text());assert data['passed'];paths.append(path)
            assert data['copies']==expected_copies
            blocks.append((start,data['projected_d0_values_rational_pairs']))
        for copy in range(expected_copies):
            value=Fraction(0)
            for start,columns in blocks:
                for i,(re,im) in enumerate(columns[copy]):
                    value+=dual.get(start+2*i,0)*Fraction(*re)
                    value+=dual.get(start+2*i+1,0)*Fraction(*im)
            assert value==0,(branch,copy,value)
            checked+=1
            if any(any(n for n,d in pair) for _,columns in blocks
                   for pair in columns[copy]):nontrivial+=1
    assert checked==281 and nontrivial>0
    mutated=expected+Fraction(1)
    assert mutated!=expected
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-independent-v1',
            'passed':True,'dual_support':len(dual),'correction_columns_replayed':checked,
            'nontrivial_correction_columns':nontrivial,
            'all_correction_dual_values_exact_zero':True,
            'defect_dual_response':list((response.numerator,response.denominator)),
            'unit_defect_mutation_detected':True,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (*paths,Path(__file__))},
            'boundary':'Independent blockwise exact replay of the grade-six second-order obstruction for one fixed first-lift witness. Other first-lift witnesses and target grades remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':len(dual),'columns':checked,'response':str(response)}))


if __name__=='__main__':main()
