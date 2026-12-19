#!/usr/bin/env python3
"""Exact scalar row identities for the complete j7 type16 first-lift prefix."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_j7_16_full_prefix_mod_v1 import (
    assemble_j7_16,BASE,OUT as MOD)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j5_j7_16_full_prefix_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j7_16()
    assert all(not any(scalar[i]) for i in (1,3,5,7,9))
    mod=json.loads(MOD.read_text())
    assert mod['passed'] and all(x['gate_rank']==1822 and
                                 x['scalar_augmented_rank']==1822
                                 for x in mod['two_prime_results'])
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==1822
    print('selected modular pivots',len(selected),flush=True)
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
    assert len(pivots)==1822
    identities=[]
    for coordinate in (0,2,4,6,8):
        row=scalar[coordinate]
        work={i:value for i,value in enumerate(row) if value}
        owner={4128+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                raise AssertionError(('scalar not in exact rowspace',coordinate,lead))
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        assert owner.pop(4128+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation
        check=[Fraction(0)]*2133
        for rowid,value in relation.items():
            for col,entry in enumerate(rows[rowid]):
                if entry:check[col]+=value*entry
        assert check==row
        identities.append({'scalar_coordinate':coordinate,
                           'support':len(relation),
                           'target_j7_16_row_support':sum(i>=3856 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
        print('exact scalar identity',coordinate,'support',len(relation),flush=True)
    report={'schema':'direct-splitting-fourform330-theta12-j5-j7-16-full-prefix-exact-v1',
            'passed':True,'joint_columns':2133,'selected_exact_independent_rows':1822,
            'five_scalar_row_identities':identities,
            'all_five_identities_all_2133_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,MOD,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for grade-five scalar first lift in the fixed-null-momentum strict fourform330 theta12 parent. Only target-j7 type16 first-lift rows are needed; higher target rows cannot restore a scalar. This does not establish unrestricted irreducibility or off-shell supergravity.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[x['support'] for x in identities],
                      'j7_16_supports':[x['target_j7_16_row_support'] for x in identities]}))


if __name__=='__main__':main()
