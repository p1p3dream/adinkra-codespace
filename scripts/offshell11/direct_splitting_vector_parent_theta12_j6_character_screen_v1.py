#!/usr/bin/env python3
"""Exact new-channel screen for a vector parent at the grade-six obstruction."""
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
OUT=BASE/'vector_parent_theta12_j6_character_screen_v1.json'
CHAR=BASE/'theta15_theta16_character_preflight_v1.json'
VECTOR_LEADING=ROOT/'docs/adynkra-11d-vector-parent-leading-complex-proof-20260912.md'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    weights=list(itertools.product((-1,1),repeat=4))
    exterior=[{(0,0,0,0):1}]+[{} for _ in range(16)]
    for weight in weights:
        for degree in range(16,0,-1):
            for old,count in list(exterior[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                exterior[degree][new]=exterior[degree].get(new,0)+count
    rho,weyl=b4.weyl_signed_rho()
    def counts(total,radical):
        character=defaultdict(int)
        for left,n in exterior[radical].items():
            for right,m in exterior[total-radical].items():
                character[tuple(left[i]+right[i] for i in range(4))]+=n*m
        return {label:b4.multiplicity(character,rho,weyl,weight)
                for label,weight in [('scalar',(0,0,0,0)),
                                     ('vector9',(2,0,0,0)),
                                     ('spinor16',(1,1,1,1))]}
    first=counts(14,6);second=counts(16,7);target=counts(15,6)
    assert first=={'scalar':4,'vector9':21,'spinor16':0}
    assert second=={'scalar':8,'vector9':26,'spinor16':0}
    assert target=={'scalar':0,'vector9':0,'spinor16':34}
    assert VECTOR_LEADING.exists()
    report={'schema':'direct-splitting-vector-parent-theta12-j6-character-screen-v1',
            'passed':True,'little_group_vector11_decomposition':{'scalar':2,'vector9':1},
            'theta14_grade_six_multiplicity':first,
            'theta16_grade_seven_multiplicity':second,
            'theta15_grade_six_multiplicity':target,
            'vector_parent_first_correction_capacity':2*first['scalar']+first['vector9'],
            'vector_parent_second_correction_capacity':2*second['scalar']+second['vector9'],
            'spin9_weyl_order':len(weyl),
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (b4.OUT,CHAR,VECTOR_LEADING,Path(__file__))},
            'boundary':'Representation-channel inventory only. It does not construct the vector-parent P320 D maps, establish a nonzero response to the exact scalar separator, preserve the existing leading quotient, or produce off-shell fields.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'first_capacity':report['vector_parent_first_correction_capacity'],
                      'second_capacity':report['vector_parent_second_correction_capacity']}))


if __name__=='__main__':main()
