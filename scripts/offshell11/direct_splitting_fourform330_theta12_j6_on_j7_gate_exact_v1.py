#!/usr/bin/env python3
"""Exact grade-six scalar identities on a sparse support of the j7 gate."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j6_on_j7_gate_mod_v1 import (
    assemble_j6_scalar,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j6_on_j7_gate_exact_v1.json'
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def modrow(row):
    return {i:value.numerator*pow(value.denominator,-1,PRIME)%PRIME
            for i,value in enumerate(row) if value}


def modsubtract(work,old,factor):
    for i,value in old.items():
        new=(work.get(i,0)-factor*value)%PRIME
        if new:work[i]=new
        else:work.pop(i,None)


def modular_identity_support(rows,scalar):
    old=modular_pivot_rows(rows[:3856],PRIME)
    assert len(old)==1718
    high=[*range(3924,3991,2),*range(4060,4269,2)]
    assert len(high)==139
    pivots={};owners={}
    for rowid in [*old,*high]:
        work=modrow(rows[rowid]);owner={rowid:1}
        while work:
            lead=min(work);pivot=pivots.get(lead)
            if pivot is None:
                inverse=pow(work[lead],-1,PRIME)
                pivots[lead]={i:value*inverse%PRIME for i,value in work.items()}
                owners[lead]={i:value*inverse%PRIME for i,value in owner.items()}
                break
            factor=work[lead]
            modsubtract(work,pivot,factor)
            modsubtract(owner,owners[lead],factor)
        else:raise AssertionError(('dependent selected row',rowid))
    assert len(pivots)==1857
    supports=[]
    for coordinate in (0,2):
        work=modrow(scalar[coordinate]);owner={}
        while work:
            lead=min(work)
            assert lead in pivots
            factor=work[lead]
            modsubtract(work,pivots[lead],factor)
            modsubtract(owner,owners[lead],factor)
        supports.append(set(owner))
    return sorted(supports[0]|supports[1]),[len(x) for x in supports]


def main():
    rows,scalar,paths=assemble_j6_scalar()
    assert all(not any(scalar[i]) for i in (1,3))
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==1990 and
                                 x['scalar_augmented_rank']==1990
                                 for x in mod['two_prime_results'])
    selected,modular_supports=modular_identity_support(rows,scalar)
    assert len(selected)==991 and modular_supports==[991,991]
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
    assert len(pivots)==991
    identities=[]
    for coordinate in (0,2):
        row=scalar[coordinate]
        work={i:value for i,value in enumerate(row) if value}
        owner={4516+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:raise AssertionError(('scalar not in exact rowspace',coordinate,lead))
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        assert owner.pop(4516+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation
        check=[Fraction(0)]*2133
        for rowid,value in relation.items():
            for col,entry in enumerate(rows[rowid]):
                if entry:check[col]+=value*entry
        assert check==row
        identities.append({'scalar_coordinate':coordinate,
                           'support':len(relation),
                           'target_j7_lift_row_support':sum(i>=3856 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
        print('exact scalar identity',coordinate,'support',len(relation),flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j6-on-j7-gate-exact-v1',
            'passed':True,'joint_columns':2133,'selected_exact_independent_rows':991,
            'two_scalar_row_identities':identities,
            'both_identities_all_2133_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for grade-six scalar first lift at fixed nonzero null momentum in the strict fourform330 theta12 parent. Higher target rows cannot restore a scalar. No unrestricted irreducibility or off-shell theorem.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[x['support'] for x in identities],
                      'j7_lift_supports':[x['target_j7_lift_row_support'] for x in identities]}))


if __name__=='__main__':main()
