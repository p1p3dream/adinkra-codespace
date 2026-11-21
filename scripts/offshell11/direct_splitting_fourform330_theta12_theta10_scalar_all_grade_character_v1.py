#!/usr/bin/env python3
"""Exact scalar multiplicities of the theta10 target by radical grade."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as b4

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_theta10_scalar_all_grade_character_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    weights=list(itertools.product((-1,1),repeat=4))
    one=[{(0,0,0,0):1}]+[{} for _ in range(10)]
    for weight in weights:
        for degree in range(10,0,-1):
            for old,count in list(one[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                one[degree][new]=one[degree].get(new,0)+count
    rho,weyl=b4.weyl_signed_rho();counts=[]
    for radical_degree in range(11):
        character=defaultdict(int)
        for left,n in one[radical_degree].items():
            for right,m in one[10-radical_degree].items():
                character[tuple(left[i]+right[i] for i in range(4))]+=n*m
        counts.append(b4.multiplicity(character,rho,weyl,(0,0,0,0)))
    assert counts==[0,1,1,2,2,5,2,2,1,1,0]
    report={'schema':'direct-splitting-fourform330-theta12-theta10-scalar-all-grade-character-v1',
            'passed':True,'target_theta_degree':10,
            'scalar_multiplicity_by_radical_grade':counts,
            'total_scalar_multiplicity':sum(counts),
            'endpoint_grades_zero_and_ten_absent':True,
            'factor_swap_symmetric':counts==counts[::-1],
            'spin9_weyl_order':len(weyl),
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (b4.OUT,Path(__file__))},
            'boundary':'Exact character inventory only. Scalar source maps, field equations and off-shell construction are separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'counts':counts}))


if __name__=='__main__':main()
