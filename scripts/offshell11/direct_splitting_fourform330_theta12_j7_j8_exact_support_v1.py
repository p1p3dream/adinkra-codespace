#!/usr/bin/env python3
"""Find a compact modular row support for exact grade-seven scalar identities."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j7_full_first_lift_j8_mod_v1 import (
    assemble_j8,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import modular_pivot_rows

OUT=BASE/'theta12_j7_j8_exact_support_v1.json'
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
    rows,scalar,paths=assemble_j8()
    assert all(not any(scalar[i]) for i in (1,3))
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==2284 and
                                 x['scalar_augmented_rank']==2284
                                 for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,PRIME)
    assert len(selected)==2284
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
    assert len(pivots)==2284
    supports=[]
    for coordinate in (0,2):
        work=modrow(scalar[coordinate]);owner={}
        while work:
            lead=min(work)
            assert lead in pivots
            factor=work[lead]
            sub(work,pivots[lead],factor)
            sub(owner,owners[lead],factor)
        supports.append(sorted(owner))
    union=sorted(set(supports[0])|set(supports[1]))
    report={'schema':'direct-splitting-fourform330-theta12-j7-j8-exact-support-v1',
            'passed':True,'prime':PRIME,'gate_rank':2284,
            'scalar_modular_support_sizes':[len(x) for x in supports],
            'union_support_size':len(union),
            'selected_row_ids':union,
            'selected_type16_j8_lift_rows':sum(4748<=i<4956 for i in union),
            'selected_type128_j8_lift_rows':sum(i>=4956 for i in union),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Modular row support only, not a characteristic-zero identity. Exact elimination and independent replay remain required.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'support':len(union),
                      'scalar_supports':report['scalar_modular_support_sizes'],
                      'j8_lift_by_type':[report['selected_type16_j8_lift_rows'],
                                         report['selected_type128_j8_lift_rows']]}))


if __name__=='__main__':main()
