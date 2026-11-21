#!/usr/bin/env python3
"""Exact scalar-positive witness on the complete grade-nine first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_full_first_lift_j9_mod_v1 import (
    assemble_j9,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j8_j9_exact_witness_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j9()
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==2457 and
                                 x['scalar_augmented_rank']==2458
                                 for x in mod['two_prime_results'])
    assert not any(scalar[1]) and any(scalar[0])
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==2457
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
    assert len(pivots)==2457
    free=[i for i in range(2544) if i not in pivots]
    assert len(free)==87
    work={i:value for i,value in enumerate(scalar[0]) if value}
    while True:
        lead=next((i for i in sorted(work) if i in pivots),None)
        if lead is None:break
        subtract(work,pivots[lead],work[lead])
    assert work and all(i in free for i in work)
    chosen=min(work)
    vector=[Fraction(0)]*2544;vector[chosen]=1
    for lead in sorted(pivots,reverse=True):
        vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items()
                          if i!=lead and vector[i])
    print('witness support',sum(bool(x) for x in vector),flush=True)
    assert all(sum(value*vector[i] for i,value in enumerate(row) if value and vector[i])==0
               for row in rows)
    reading=sum(value*vector[i] for i,value in enumerate(scalar[0]) if value and vector[i])
    assert reading==work[chosen] and reading
    assert sum(value*vector[i] for i,value in enumerate(scalar[1]) if value and vector[i])==0
    report={'schema':'direct-splitting-fourform330-theta12-j8-j9-exact-witness-v1',
            'passed':True,'gate_rows':5752,'joint_columns':2544,
            'selected_exact_independent_rows':2457,
            'free_columns_from_selected_pivots':87,
            'scalar_rank_on_exact_gate_kernel_at_least':1,
            'witness_free_column':chosen,
            'witness_support':[[i,value.numerator,value.denominator]
                               for i,value in enumerate(vector) if value],
            'scalar_real_reading':[reading.numerator,reading.denominator],
            'all_5752_gate_rows_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Exact scalar-positive necessary first-lift witness only through target grade nine in the fixed-null-momentum strict parent. Later target equations, higher momentum orders, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'support':len(report['witness_support']),
                      'reading':str(reading)}),flush=True)


if __name__=='__main__':main()
