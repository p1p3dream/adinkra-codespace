#!/usr/bin/env python3
"""Exact grade-seven scalar row identities on the complete j8 first-lift gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j7_full_first_lift_j8_mod_v1 import (
    assemble_j8,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import subtract

SUPPORT=BASE/'theta12_j7_j8_exact_support_v1.json'
OUT=BASE/'theta12_j7_j8_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j8()
    assert all(not any(scalar[i]) for i in (1,3))
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==2284 and
                                 x['scalar_augmented_rank']==2284
                                 for x in mod['two_prime_results'])
    support=json.loads(SUPPORT.read_text())
    assert support['passed'] and support['gate_rank']==2284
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
    identities=[]
    for coordinate in (0,2):
        row=scalar[coordinate]
        work={i:value for i,value in enumerate(row) if value}
        owner={5276+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                raise AssertionError(('scalar not in exact rowspace',coordinate,lead))
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        assert owner.pop(5276+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation
        check=[Fraction(0)]*2394
        for rowid,value in relation.items():
            for col,entry in enumerate(rows[rowid]):
                if entry:check[col]+=value*entry
        assert check==row
        identities.append({'scalar_coordinate':coordinate,
                           'support':len(relation),
                           'target_j8_16_row_support':sum(4748<=i<4956 for i in relation),
                           'target_j8_128_row_support':sum(i>=4956 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
        print('exact scalar identity',coordinate,'support',len(relation),flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j7-j8-exact-v1',
            'passed':True,'joint_columns':2394,
            'selected_exact_independent_rows':len(selected),
            'two_scalar_row_identities':identities,
            'both_identities_all_2394_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,SUPPORT,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for grade-seven scalar first lift at fixed nonzero null momentum in the strict fourform330 theta12 parent. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'supports':[x['support'] for x in identities],
                      'j8_16_supports':[x['target_j8_16_row_support'] for x in identities],
                      'j8_128_supports':[x['target_j8_128_row_support'] for x in identities]}))


if __name__=='__main__':main()
