#!/usr/bin/env python3
"""Exact scalar-row identity on the full grade-six second-order gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_second_j6_full_gate_mod_v1 import (
    assemble,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    subtract)

SUPPORT=BASE/'theta12_j8_second_j6_full_exact_support_v1.json'
OUT=BASE/'theta12_j8_second_j6_full_exact_compact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,selected_first,paths=assemble()
    assert not any(scalar[1]) and any(scalar[0])
    mod=json.loads(MOD.read_text());assert mod['passed']
    assert all(x['first_lift_rank']==2566 and
               x['full_grade_six_second_order_rank']==2822 and
               x['scalar_augmented_rank']==2822
               for x in mod['two_prime_results'])
    support=json.loads(SUPPORT.read_text());assert support['passed']
    selected=support['selected_row_ids']
    assert len(selected)==1359 and selected==sorted(set(selected))
    print('selected modular identity rows',len(selected),flush=True)
    pivots={}
    for index,rowid in enumerate(selected):
        work={i:value for i,value in enumerate(rows[rowid]) if value}
        owner={rowid:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]=({i:value/factor for i,value in work.items()},
                              {i:value/factor for i,value in owner.items()})
                break
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        else:raise AssertionError(('selected row lost exact rank',rowid))
        if (index+1)%100==0:print('exact pivots',index+1,flush=True)
    assert len(pivots)==1359
    work={i:value for i,value in enumerate(scalar[0]) if value}
    owner={3226:Fraction(1)}
    while work:
        lead=min(work);old=pivots.get(lead)
        if old is None:raise AssertionError(('scalar not in exact rowspace',lead))
        pivot,expression=old;factor=work[lead]
        subtract(work,pivot,factor);subtract(owner,expression,factor)
    assert owner.pop(3226)==1
    relation={i:-value for i,value in owner.items() if value}
    assert relation
    check=[Fraction(0)]*2928
    for rowid,value in relation.items():
        for col,entry in enumerate(rows[rowid]):
            if entry:check[col]+=value*entry
    assert check==scalar[0]
    identity={'scalar_coordinate':0,'support':len(relation),
              'first_lift_row_support':sum(i<2566 for i in relation),
              'second_order_16_row_support':sum(2566<=i<2838 for i in relation),
              'second_order_128_row_support':sum(i>=2838 for i in relation),
              'terms':[[i,value.numerator,value.denominator]
                       for i,value in sorted(relation.items())]}
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-full-exact-compact-v1',
            'passed':True,'joint_columns':2928,'selected_exact_independent_rows':len(selected),
            'scalar_row_identity':identity,'identity_all_2928_columns_exact_zero':True,
            'selected_first_lift_row_ids':selected_first,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,SUPPORT,Path(__file__)])},
            'boundary':'Exact no-grade-eight-scalar result for the regular strict parent fixed-null leading-plus-first-plus-second correction gate through second-order target grade six. Other parent classes, singular constructions, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':len(relation),
                      'first_lift_support':identity['first_lift_row_support'],
                      'second_16_support':identity['second_order_16_row_support'],
                      'second_128_support':identity['second_order_128_row_support']}),flush=True)


if __name__=='__main__':main()
