#!/usr/bin/env python3
"""Monotone j4 scalar survival test with j6 type16 lift and k7/126 corrections."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_j6_symbol_prefix_mod_v1 import (
    assemble_symbol_prefix,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_SOURCE,OFFSETS6_CORRECTION)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j4_j6_16_126_prefix_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    old,scalar,paths=assemble_symbol_prefix()
    rows=[row+[Fraction(0)]*84 for row in old]
    lift=[[Fraction(0)]*1549 for _ in range(272)]
    for _,branch in BRANCHES:
        for mode,k,start in (('momentum',6,823+OFFSETS6_SOURCE[branch]),
                             ('correction',6,1024+OFFSETS6_CORRECTION[branch])):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j6_16_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_rows']==136
            for copy,values in enumerate(data['projected_values_rational_pairs']):
                for i,(re,im) in enumerate(values):
                    lift[2*i][start+copy]=Fraction(*re)
                    lift[2*i+1][start+copy]=Fraction(*im)
    path=BASE/'theta14_correction_k7_126_j6_16_compact_v1.json'
    data=json.loads(path.read_text());paths.append(path)
    assert data['passed'] and data['target_rows']==136 and len(data['copies'])==84
    for copy,values in enumerate(data['projected_values_rational_pairs']):
        for i,(re,im) in enumerate(values):
            lift[2*i][1465+copy]=Fraction(*re)
            lift[2*i+1][1465+copy]=Fraction(*im)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*84 for row in scalar]
    result=[]
    for prime in (65519,65521):
        rank=rank_mod(rows,prime)
        augmented=rank_mod([*rows,*scalar],prime)
        result.append({'prime':prime,'gate_rank':rank,
                       'scalar_augmented_rank':augmented,
                       'scalar_rank_on_gate_kernel':augmented-rank})
    report={'schema':'direct-splitting-fourform330-theta12-j4-j6-16-126-prefix-mod-v1',
            'passed':True,'joint_columns':1549,'rows':3112,
            'target_j6_type16_first_lift_real_rows':272,
            'grade_seven_correction_columns_included':84,
            'two_prime_results':result,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set(paths)},
            'boundary':'Modular necessary gate before k7 correction branches 36/84 and j6 type128 first-lift rows. Scalar survival is monotone under adding columns, but not added rows; exact witness remains required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':result}))


if __name__=='__main__':main()
