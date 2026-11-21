#!/usr/bin/env python3
"""Exact grade-seven scalar minor on the new grade-nine source family."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta12_j7_scalar_source_k9_84n_v1.json'
TARGET=BASE/'theta12_scalar_target_theta10_j7_swap_v1.json'
HIGH=BASE/'theta12_j7_scalar_high_k_zero_v1.json'
OUT=BASE/'theta12_j7_k9_84n_scalar_minor_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source=json.loads(SOURCE.read_text())
    target=json.loads(TARGET.read_text())
    high=json.loads(HIGH.read_text())
    assert source['passed'] and target['passed'] and high['passed']
    assert source['source_radical_degree']==9 and source['branch']=='84n'
    assert target['invariant_dimension']==2
    values=source['scalar_pivot_values_rational_pairs']
    a=[Fraction(*part) for part in values[0][0]]
    b=[Fraction(*part) for part in values[0][1]]
    c=[Fraction(*part) for part in values[1][0]]
    d=[Fraction(*part) for part in values[1][1]]
    assert a[1]==b[1]==c[1]==d[1]==0
    determinant=a[0]*d[0]-b[0]*c[0]
    assert determinant==61440
    report={'schema':'direct-splitting-fourform330-theta12-j7-k9-scalar-minor-v1',
            'passed':True,'source_radical_degree':9,'branch':'84n',
            'source_copies':[0,1],
            'scalar_coordinate_matrix':[[list(a[0].as_integer_ratio()),
                                         list(b[0].as_integer_ratio())],
                                        [list(c[0].as_integer_ratio()),
                                         list(d[0].as_integer_ratio())]],
            'determinant':[determinant.numerator,determinant.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (SOURCE,TARGET,HIGH,Path(__file__))},
            'boundary':'Exact source-only scalar rank two. Grade-nine source columns first enter target-grade-eight equations; no first-lift witness or scalar survival claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'determinant':str(determinant)}))


if __name__=='__main__':main()
