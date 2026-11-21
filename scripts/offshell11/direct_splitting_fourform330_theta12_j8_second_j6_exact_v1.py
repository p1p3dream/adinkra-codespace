#!/usr/bin/env python3
"""Characteristic-zero grade-six second-order membership certificate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_second_j6_gate_mod_v1 import (
    assemble,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j8_second_j6_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(value):return [value.numerator,value.denominator]


def main():
    rows,defect,paths=assemble()
    mod=json.loads(MOD.read_text());assert mod['passed']
    rank=mod['two_prime_results'][0]['correction_rank']
    assert all(x['correction_rank']==rank for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==rank
    print('selected modular pivots',rank,flush=True)
    pivots={}
    for index,rowid in enumerate(selected):
        work={i:value for i,value in enumerate(rows[rowid]) if value}
        rhs=defect[rowid]
        combo={rowid:Fraction(1)}
        for lead,record in sorted(pivots.items()):
            if lead not in work:continue
            factor=work[lead]
            subtract(work,record['row'],factor)
            rhs-=factor*record['rhs']
            subtract(combo,record['combo'],factor)
        assert work,(index,rowid)
        lead=min(work);factor=work[lead]
        pivots[lead]={'row':{i:value/factor for i,value in work.items()},
                      'rhs':rhs/factor,'selected_row':rowid,
                      'combo':{i:value/factor for i,value in combo.items()}}
        if (index+1)%50==0:print('exact pivots',index+1,flush=True)
    assert len(pivots)==rank
    obstruction=None;checked=0
    for rowid,row in enumerate(rows):
        work={i:value for i,value in enumerate(row) if value}
        rhs=defect[rowid]
        for lead,record in sorted(pivots.items()):
            if lead not in work:continue
            factor=work[lead]
            subtract(work,record['row'],factor)
            rhs-=factor*record['rhs']
        assert not work,('modular pivot selection missed exact rank',rowid)
        checked+=1
        if rhs and obstruction is None:
            combo={rowid:Fraction(1)};check={i:value for i,value in enumerate(row) if value}
            for lead,record in sorted(pivots.items()):
                if lead not in check:continue
                factor=check[lead]
                subtract(check,record['row'],factor)
                subtract(combo,record['combo'],factor)
            assert not check
            assert sum(coefficient*defect[i] for i,coefficient in combo.items())==rhs
            obstruction={'target_row':rowid,'defect_residual':pair(rhs),
                         'dual_support':[[i,*pair(value)] for i,value in sorted(combo.items())],
                         'dual_support_count':len(combo)}
    if obstruction is None:
        vector=[Fraction(0)]*281
        for lead,record in sorted(pivots.items(),reverse=True):
            vector[lead]=record['rhs']-sum(value*vector[i]
                for i,value in record['row'].items() if i!=lead and vector[i])
        assert all(sum(value*vector[i] for i,value in enumerate(row) if value and vector[i])==rhs
                   for row,rhs in zip(rows,defect))
        outcome='grade_six_defect_in_correction_image'
        certificate={'solution_support':[[i,*pair(value)] for i,value in enumerate(vector) if value],
                     'solution_support_count':sum(bool(x) for x in vector)}
    else:
        outcome='fixed_witness_grade_six_obstructed'
        certificate=obstruction
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-exact-v1',
            'passed':True,'outcome':outcome,'exact_correction_rank':rank,
            'all_660_rows_checked_exact':checked==660,
            'selected_pivot_row_ids':selected,'certificate':certificate,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (*paths,MOD,Path(__file__))},
            'boundary':'Characteristic-zero second-order grade-six membership for one fixed first-lift scalar witness. Other first-lift witnesses and remaining target grades are not decided.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'outcome':outcome,'rank':rank,'certificate':
                      certificate if outcome!='grade_six_defect_in_correction_image' else
                      {'solution_support_count':certificate['solution_support_count']}}),flush=True)


if __name__=='__main__':main()
