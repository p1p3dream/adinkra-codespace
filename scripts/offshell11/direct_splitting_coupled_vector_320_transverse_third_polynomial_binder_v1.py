#!/usr/bin/env python3
"""Bind every coefficient of the fixed transverse third-order projected equation."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE/'coupled_vector_320_transverse_third_polynomial_binder_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(name):
    path = BASE/name
    item = json.loads(path.read_text())
    assert item['passed'],path
    return path,item

def main():
    assert not OUT.exists()
    lower_path,lower = read('coupled_vector_320_transverse_second_binder_v1.json')
    assert len(lower['equation_coefficients_zero'])==6
    zero_path,zero = read('coupled_vector_320_theta2_third_full_forward_v1.json')
    assert zero['nonzero_full_residual_keys']==0
    one_path,one = read('coupled_vector_320_transverse_third_s1_full_binder_v2.json')
    two_path,two = read('coupled_vector_320_transverse_third_s2_full_binder_v1.json')
    three_path,three = read('coupled_vector_320_transverse_third_s3_binder_v1.json')
    assert all(value==0 for value in one['full_nonzero_residual_keys_by_grade'].values())
    assert all(value==0 for value in two['full_nonzero_residual_keys_by_grade'].values())
    assert three['final_full_nonzero_residual_keys']==0
    assert three['coefficient']=='t^3 s^3'
    assert three['momentum_family']=='p=t(v1+s w1)'
    assert lower['formal_source'].startswith('a0+t(')
    paths = [lower_path,zero_path,one_path,two_path,three_path,Path(__file__)]
    report = {'schema':'coupled-vector-320-transverse-third-polynomial-binder-v1',
              'passed':True,'momentum_family':'p=t(v1+s w1)',
              'formal_source_through_second_order':lower['formal_source'],
              'projected_equation_zero_coefficients':[
                  *lower['equation_coefficients_zero'],
                  't^3 s^0','t^3 s^1','t^3 s^2','t^3 s^3'],
              'third_order_full_residual_keys':{'s0':zero['nonzero_full_residual_keys'],
                                                's1':sum(one['full_nonzero_residual_keys_by_grade'].values()),
                                                's2':sum(two['full_nonzero_residual_keys_by_grade'].values()),
                                                's3':three['final_full_nonzero_residual_keys']},
              'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
              'scope':'Polynomial projected-equation solution through momentum order three for one fixed scalar-led coupled four-form/vector source. Fourth through fifteenth diagonal recurrences, old source constraints, intrinsic physical image, gauge quotient, supersymmetry closure and irreducibility remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':True,
                      'coefficients':len(report['projected_equation_zero_coefficients'])}))

if __name__=='__main__':
    main()
