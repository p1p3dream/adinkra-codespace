#!/usr/bin/env python3
"""Exact grade-nine scalar row identity on the complete j10 first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j9_full_first_lift_j10_mod_v1 import (
    assemble_j10,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import subtract

SUPPORT=BASE/'theta12_j9_j10_exact_support_v1.json'
OUT=BASE/'theta12_j9_j10_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j10()
    assert not any(scalar[1]) and any(scalar[0])
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==2531 and
                                 x['scalar_augmented_rank']==2531
                                 for x in mod['two_prime_results'])
    support=json.loads(SUPPORT.read_text())
    assert support['passed'] and support['gate_rank']==2531
    selected=support['selected_row_ids']
    assert selected==sorted(set(selected))
    print('selected modular identity support',len(selected),flush=True)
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
    assert len(pivots)==len(selected)
    work={i:value for i,value in enumerate(scalar[0]) if value}
    owner={5988:Fraction(1)}
    while work:
        lead=min(work);old=pivots.get(lead)
        if old is None:raise AssertionError(('scalar not in exact rowspace',lead))
        pivot,expression=old;factor=work[lead]
        subtract(work,pivot,factor);subtract(owner,expression,factor)
    assert owner.pop(5988)==1
    relation={i:-value for i,value in owner.items() if value}
    assert relation
    check=[Fraction(0)]*2610
    for rowid,value in relation.items():
        for col,entry in enumerate(rows[rowid]):
            if entry:check[col]+=value*entry
    assert check==scalar[0]
    identity={'scalar_coordinate':0,'support':len(relation),
              'target_j10_16_row_support':sum(5788<=i<5876 for i in relation),
              'target_j10_128_row_support':sum(i>=5876 for i in relation),
              'terms':[[i,value.numerator,value.denominator]
                       for i,value in sorted(relation.items())]}
    report={'schema':'direct-splitting-fourform330-theta12-j9-j10-exact-v1',
            'passed':True,'joint_columns':2610,
            'selected_exact_independent_rows':len(selected),
            'scalar_row_identity':identity,
            'identity_all_2610_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,SUPPORT,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for grade-nine scalar first lift at fixed nonzero null momentum in the strict fourform330 theta12 parent. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'support':len(relation),
                      'j10_16_support':identity['target_j10_16_row_support'],
                      'j10_128_support':identity['target_j10_128_row_support']}),flush=True)


if __name__=='__main__':main()
