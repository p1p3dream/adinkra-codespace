#!/usr/bin/env python3
"""Exact scalar-positive first lift satisfying the grade-six second-order dual."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_second_j6_all_first_lift_mod_v1 import (
    assemble,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j8_second_j6_exact_survivor_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,dual,paths=assemble()
    mod=json.loads(MOD.read_text());assert mod['passed']
    assert all(x['first_lift_rank']==2566 and
               x['with_second_order_grade_six_dual']==2567 and
               x['with_grade_eight_scalar']==2568
               for x in mod['two_prime_results'])
    gate=[*rows,dual]
    selected=modular_pivot_rows(gate,65521)
    assert len(selected)==2567
    print('selected modular pivots',len(selected),flush=True)
    pivots={}
    for index,rowid in enumerate(selected):
        work={i:value for i,value in enumerate(gate[rowid]) if value}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]={i:value/factor for i,value in work.items()}
                break
            subtract(work,old,work[lead])
        else:raise AssertionError(('selected row lost exact rank',rowid))
        if (index+1)%100==0:print('exact pivots',index+1,flush=True)
    assert len(pivots)==2567
    free=[i for i in range(2647) if i not in pivots]
    assert len(free)==80
    work={i:value for i,value in enumerate(scalar[0]) if value}
    while True:
        lead=next((i for i in sorted(work) if i in pivots),None)
        if lead is None:break
        subtract(work,pivots[lead],work[lead])
    assert work and all(i in free for i in work)
    chosen=min(work)
    vector=[Fraction(0)]*2647;vector[chosen]=1
    for lead in sorted(pivots,reverse=True):
        vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items()
                          if i!=lead and vector[i])
    print('witness support',sum(bool(x) for x in vector),flush=True)
    assert all(sum(value*vector[i] for i,value in enumerate(row)
                   if value and vector[i])==0 for row in gate)
    reading=sum(value*vector[i] for i,value in enumerate(scalar[0]) if value and vector[i])
    assert reading==work[chosen] and reading
    assert sum(value*vector[i] for i,value in enumerate(scalar[1]) if value and vector[i])==0
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-exact-survivor-v1',
            'passed':True,'first_lift_rows':6100,'second_order_dual_rows':1,
            'joint_columns':2647,'selected_exact_independent_rows':2567,
            'free_columns':80,'witness_free_column':chosen,
            'witness_support':[[i,value.numerator,value.denominator]
                               for i,value in enumerate(vector) if value],
            'witness_support_count':sum(bool(x) for x in vector),
            'scalar_real_reading':[reading.numerator,reading.denominator],
            'all_6101_necessary_rows_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Exact scalar-positive first-lift witness satisfying one grade-six second-order coker dual. It does not supply a theta16 second correction or satisfy other second-order target grades.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':report['witness_support_count'],
                      'reading':str(reading)}),flush=True)


if __name__=='__main__':main()
