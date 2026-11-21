#!/usr/bin/env python3
"""Exact scalar rowspace identity for the whole theta12 low first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import assemble,BASE

OUT=BASE/'theta12_whole_low_gate_exact_v1.json'
MOD=BASE/'theta12_whole_low_gate_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract(remaining,old,factor):
    for index,value in old.items():
        next_value=remaining.get(index,0)-factor*value
        if next_value:remaining[index]=next_value
        else:remaining.pop(index,None)


def main():
    joint,scalar,paths,source,correction=assemble()
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(d['joint_rank']==332 and
                                 d['scalar_augmented_rank']==332
                                 for d in mod['two_prime_results'])
    pivots={};dependent=0
    for rowid,row in enumerate(joint):
        remaining={i:value for i,value in enumerate(row) if value}
        expression={rowid:Fraction(1)}
        while remaining:
            lead=min(remaining);prior=pivots.get(lead)
            if prior is None:
                scale=remaining[lead]
                pivots[lead]=({i:value/scale for i,value in remaining.items()},
                              {i:value/scale for i,value in expression.items()})
                break
            old,owner=prior;factor=remaining[lead]
            subtract(remaining,old,factor)
            subtract(expression,owner,factor)
        else:dependent+=1
    assert len(pivots)==332 and dependent==len(joint)-332
    remaining={i:value for i,value in enumerate(scalar) if value}
    expression={len(joint):Fraction(1)}
    while remaining:
        lead=min(remaining);old,owner=pivots[lead];factor=remaining[lead]
        subtract(remaining,old,factor)
        subtract(expression,owner,factor)
    assert expression.pop(len(joint))==1
    relation={i:-value for i,value in expression.items() if value}
    assert relation
    assert all(sum(value*joint[i][col] for i,value in relation.items())==scalar[col]
               for col in range(457))
    rows=[]
    for i,value in sorted(relation.items()):
        rows.append({'row':i,'kind':'symbol' if i<392 else 'first_lift',
                     'numerator':value.numerator,'denominator':value.denominator})
    report={'schema':'direct-splitting-fourform330-theta12-whole-low-gate-exact-v1',
            'passed':True,'source_columns':249,'correction_columns':208,
            'symbol_real_rows':392,'first_lift_real_rows':304,
            'exact_joint_rank':len(pivots),'exact_scalar_augmented_rank':len(pivots),
            'scalar_row_identity':rows,'scalar_row_identity_support':len(rows),
            'all_457_columns_exact_residual_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD])},
            'boundary':'Exact scalar-zero theorem on the whole necessary k0..4 source/j0..3 symbol plus j1..3 first-lift gate. Higher source and target grades may enter a full theta12 formulation, but cannot alter these selected equations or this lowest scalar row.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':len(pivots),'identity_support':len(rows)}))


if __name__=='__main__':main()
