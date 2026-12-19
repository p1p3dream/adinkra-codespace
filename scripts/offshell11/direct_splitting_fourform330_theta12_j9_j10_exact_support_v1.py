#!/usr/bin/env python3
"""Find compact modular row support for the grade-nine scalar identity."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j9_full_first_lift_j10_mod_v1 import (
    assemble_j10,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import modular_pivot_rows

OUT=BASE/'theta12_j9_j10_exact_support_v1.json'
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
    rows,scalar,paths=assemble_j10()
    assert not any(scalar[1]) and any(scalar[0])
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==2531 and
                                 x['scalar_augmented_rank']==2531
                                 for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,PRIME)
    assert len(selected)==2531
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
    assert len(pivots)==2531
    work=modrow(scalar[0]);owner={}
    while work:
        lead=min(work)
        assert lead in pivots
        factor=work[lead]
        sub(work,pivots[lead],factor)
        sub(owner,owners[lead],factor)
    support=sorted(owner)
    report={'schema':'direct-splitting-fourform330-theta12-j9-j10-exact-support-v1',
            'passed':True,'prime':PRIME,'gate_rank':2531,
            'scalar_modular_support_size':len(support),
            'selected_row_ids':support,
            'selected_type16_j10_lift_rows':sum(5788<=i<5876 for i in support),
            'selected_type128_j10_lift_rows':sum(i>=5876 for i in support),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Modular row support only, not a characteristic-zero identity. Exact elimination and independent replay remain required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'support':len(support),
                      'j10_lift_by_type':[report['selected_type16_j10_lift_rows'],
                                          report['selected_type128_j10_lift_rows']]}),flush=True)


if __name__=='__main__':main()
