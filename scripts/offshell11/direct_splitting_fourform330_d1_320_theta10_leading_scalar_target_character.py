#!/usr/bin/env python3
"""Exact Spin9 scalar multiplicity of the theta-eight L330 target."""
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as b4

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_leading_scalar_target_character.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def one_spinor_characters(max_degree):
    weights=list(itertools.product((-1,1),repeat=4))
    table=[{(0,0,0,0):1}]+[{} for _ in range(max_degree)]
    for weight in weights:
        for degree in range(max_degree,0,-1):
            for old,count in list(table[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                table[degree][new]=table[degree].get(new,0)+count
    return table


def main():
    one=one_spinor_characters(8)
    rho,weyl=b4.weyl_signed_rho()
    split=[]
    for radical_degree in range(9):
        active_degree=8-radical_degree
        product={}
        for left,left_count in one[radical_degree].items():
            for right,right_count in one[active_degree].items():
                weight=tuple(left[i]+right[i] for i in range(4))
                product[weight]=product.get(weight,0)+left_count*right_count
        multiplicity=b4.multiplicity(product,rho,weyl,(0,0,0,0))
        split.append({'radical_degree':radical_degree,
                      'active_degree':active_degree,
                      'zero_weight_columns':product.get((0,0,0,0),0),
                      'weight_support':len(product),
                      'scalar_multiplicity':multiplicity})
    counts=[x['scalar_multiplicity'] for x in split]
    if counts!=[1,1,2,2,5,2,2,1,1] or sum(counts)!=17:
        raise AssertionError(('theta8 target scalar multiplicity',counts))
    full=b4.character_weights()[8]
    if b4.multiplicity(full,rho,weyl,(0,0,0,0))!=17:
        raise AssertionError('independent full32 character')
    report={'schema':'direct-splitting-fourform330-theta10-leading-scalar-target-character-v1',
            'passed':True,'target_theta_degree':8,
            'scalar_multiplicity':17,'by_radical_degree':split,
            'factor_swap_symmetry':counts==counts[::-1],
            'full32_character_scalar_multiplicity':17,
            'weyl_group_order':len(weyl),
            'bindings':{str(b4.OUT.relative_to(ROOT)):sha(b4.OUT)},
            'boundary':'Exact character only. No physical theta-eight scalar basis, '
                       'detecting coordinate set, L330 source map or P320 symbol kernel.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'target_scalar_multiplicity':17,'by_radical_degree':counts}),flush=True)


if __name__=='__main__':main()
