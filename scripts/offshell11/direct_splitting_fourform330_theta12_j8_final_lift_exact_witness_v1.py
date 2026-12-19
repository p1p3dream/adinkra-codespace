#!/usr/bin/env python3
"""Exact scalar-positive witness through every first-lift target grade."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_final_lift_j13_mod_v1 import (
    assemble_j13,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j8_final_lift_exact_witness_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j13()
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and mod['gate_results'][-1]['target_grade_through']==13
    results=mod['gate_results'][-1]['two_prime_results']
    rank=results[0]['gate_rank']
    assert all(x['gate_rank']==rank and x['scalar_augmented_rank']==rank+1
               for x in results)
    assert not any(scalar[1]) and any(scalar[0])
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==rank
    print('selected modular gate pivots',len(selected),flush=True)
    pivots={}
    for index,rowid in enumerate(selected):
        work={i:value for i,value in enumerate(rows[rowid]) if value}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]={i:value/factor for i,value in work.items()}
                break
            subtract(work,old,work[lead])
        else:raise AssertionError(('selected row lost exact rank',rowid))
        if (index+1)%100==0:print('exact pivots',index+1,flush=True)
    assert len(pivots)==rank
    free=[i for i in range(2647) if i not in pivots]
    assert len(free)==2647-rank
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
    assert all(sum(value*vector[i] for i,value in enumerate(row) if value and vector[i])==0
               for row in rows)
    reading=sum(value*vector[i] for i,value in enumerate(scalar[0]) if value and vector[i])
    assert reading==work[chosen] and reading
    assert sum(value*vector[i] for i,value in enumerate(scalar[1]) if value and vector[i])==0
    report={'schema':'direct-splitting-fourform330-theta12-j8-final-lift-exact-witness-v1',
            'passed':True,'gate_rows':6100,'joint_columns':2647,
            'selected_exact_independent_rows':rank,
            'free_columns_from_selected_pivots':2647-rank,
            'scalar_rank_on_exact_gate_kernel_at_least':1,
            'witness_free_column':chosen,
            'witness_support':[[i,value.numerator,value.denominator]
                               for i,value in enumerate(vector) if value],
            'scalar_real_reading':[reading.numerator,reading.denominator],
            'all_6100_gate_rows_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Exact scalar-positive necessary first-lift witness through all target grades in the fixed-null-momentum strict parent. Higher momentum orders, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'support':len(report['witness_support']),
                      'reading':str(reading)}),flush=True)


if __name__=='__main__':main()
