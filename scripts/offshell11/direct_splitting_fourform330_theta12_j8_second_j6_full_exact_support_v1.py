#!/usr/bin/env python3
"""Compact modular row support for the full second-order scalar identity."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_second_j6_full_gate_mod_v1 import (
    assemble,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import modular_pivot_rows

OUT=BASE/'theta12_j8_second_j6_full_exact_support_v1.json'
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def modrow(row):
    return {i:value.numerator*pow(value.denominator,-1,PRIME)%PRIME
            for i,value in enumerate(row) if value}


def sub(work,old,factor):
    for i,value in old.items():
        new=(work.get(i,0)-factor*value)%PRIME
        if new:work[i]=new
        else:work.pop(i,None)


def main():
    rows,scalar,selected_first,paths=assemble()
    assert not any(scalar[1]) and any(scalar[0])
    mod=json.loads(MOD.read_text());assert mod['passed']
    assert all(x['full_grade_six_second_order_rank']==2822 and
               x['scalar_augmented_rank']==2822 for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,PRIME)
    assert len(selected)==2822
    pivots={};owners={}
    for index,rowid in enumerate(selected):
        work=modrow(rows[rowid]);owner={rowid:1}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                inverse=pow(work[lead],-1,PRIME)
                pivots[lead]={i:value*inverse%PRIME for i,value in work.items()}
                owners[lead]={i:value*inverse%PRIME for i,value in owner.items()}
                break
            factor=work[lead]
            sub(work,old,factor);sub(owner,owners[lead],factor)
        else:raise AssertionError(('dependent selected row',rowid))
        if (index+1)%200==0:print('modular pivots',index+1,flush=True)
    work=modrow(scalar[0]);owner={}
    while work:
        lead=min(work);assert lead in pivots
        factor=work[lead]
        sub(work,pivots[lead],factor);sub(owner,owners[lead],factor)
    support=sorted(owner)
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-full-exact-support-v1',
            'passed':True,'prime':PRIME,'gate_rank':2822,
            'scalar_modular_support_size':len(support),
            'selected_row_ids':support,
            'first_lift_row_support':sum(i<2566 for i in support),
            'second_16_row_support':sum(2566<=i<2838 for i in support),
            'second_128_row_support':sum(i>=2838 for i in support),
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in set([*paths,MOD,Path(__file__)])},
            'boundary':'Modular scalar-identity support only. Exact rational identity and independent replay remain required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':len(support),
                      'by_type':[report['first_lift_row_support'],
                                 report['second_16_row_support'],
                                 report['second_128_row_support']]}),flush=True)


if __name__=='__main__':main()
