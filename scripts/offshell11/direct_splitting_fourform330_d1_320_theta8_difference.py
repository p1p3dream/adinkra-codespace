#!/usr/bin/env python3
"""Normalize the 28-term scalar-positive selected-row difference."""
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
KERNEL=BASE/'theta8_leading_joint_j2_kernel.json'
OUTER=BASE/'theta8_leading_joint_j2_outer_probe.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    kernel=json.loads(KERNEL.read_text())
    outer=json.loads(OUTER.read_text())
    if not kernel['passed'] or not outer['passed']:
        raise AssertionError('input receipt')
    witnesses=kernel['witnesses']
    if len(witnesses)!=2 or len(outer['witness_outputs'])!=2:
        raise AssertionError('two witnesses')
    coefficients=[]
    for w in witnesses:
        coefficients.append({tuple(item[:3]):item[3]
                             for item in w['coefficients']})
    diff={key:coefficients[0].get(key,0)-coefficients[1].get(key,0)
          for key in set(coefficients[0])|set(coefficients[1])}
    diff={key:value for key,value in diff.items() if value}
    divisor=math.gcd(*(abs(value) for value in diff.values()))
    normalized={key:value//divisor for key,value in diff.items()}
    j5=[]
    for w in outer['witness_outputs']:
        j5.append([tuple(Fraction(*x) for x in pair)
                   for pair in w['values'][100:]])
    if j5[0]!=j5[1]:
        raise AssertionError('j5 selected outputs differ')
    scalar=[(Fraction(*witnesses[0]['scalar_coordinates'][i])-
             Fraction(*witnesses[1]['scalar_coordinates'][i]))/divisor
            for i in range(2)]
    if not any(scalar):
        raise AssertionError('scalar vanished')
    out=BASE/'theta8_leading_28term_selected_difference.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-28term-selected-difference-v1',
            'passed':True,'source_support':len(normalized),'normalization_gcd':divisor,
            'coefficients':[[*key,value] for key,value in sorted(normalized.items())],
            'scalar_coordinates':[[x.numerator,x.denominator] for x in scalar],
            'selected_central_complex_rows_zero':4000,
            'selected_j2_complex_rows_zero':100,
            'selected_j5_complex_rows_zero':100,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (KERNEL,OUTER)},
            'boundary':'Exact nonzero scalar on 4200 selected complex rows '
                       'only. Off-sample central, j1/j6 and full P320 d0 '
                       'remain untested. This is not a p=0 symbol solution.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'source_support':len(normalized),
                      'scalar_coordinates':report['scalar_coordinates']}))


if __name__=='__main__':main()
