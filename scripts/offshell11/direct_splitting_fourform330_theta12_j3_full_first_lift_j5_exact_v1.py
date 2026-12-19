#!/usr/bin/env python3
"""Exact scalar identities for the complete j3 first-lift gate through j5."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    assemble_full,BASE)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j3_full_first_lift_j5_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_full()
    assert len(rows)==2388 and all(len(row)==1282 for row in rows)
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==1096
    pivots={}
    for rowid in selected:
        work={i:value for i,value in enumerate(rows[rowid]) if value}
        owner={rowid:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]=({i:value/factor for i,value in work.items()},
                              {i:value/factor for i,value in owner.items()})
                break
            pivot,expression=old
            factor=work[lead]
            subtract(work,pivot,factor)
            subtract(owner,expression,factor)
        else:raise AssertionError('selected row lost exact rank')
    assert len(pivots)==1096
    identities=[]
    for coordinate,row in enumerate(scalar):
        work={i:value for i,value in enumerate(row) if value}
        owner={2388+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:raise AssertionError(('scalar not in selected rowspace',coordinate,lead))
            pivot,expression=old
            factor=work[lead]
            subtract(work,pivot,factor)
            subtract(owner,expression,factor)
        assert owner.pop(2388+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation and all(
            sum(value*rows[i][col] for i,value in relation.items())==row[col]
            for col in range(1282))
        identities.append({'scalar_coordinate':coordinate,'support':len(relation),
                           'target_j5_16_row_support':sum(1860<=i<2068 for i in relation),
                           'target_j5_128_row_support':sum(i>=2068 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
    report={'schema':'direct-splitting-fourform330-theta12-j3-full-first-lift-j5-exact-v1',
            'passed':True,'source_columns':633,'correction_columns':649,
            'selected_exact_independent_rows':1096,
            'two_scalar_row_identities':identities,
            'both_identities_all_1282_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for the fixed-null-momentum theta12 leading and theta14 correction j3 scalar first-lift system projected through target radical grade five. Does not prove unrestricted irreducibility, all-momentum nonexistence, or off-shell supergravity.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identity_supports':[x['support'] for x in identities],
                      'j5_16_supports':[x['target_j5_16_row_support'] for x in identities],
                      'j5_128_supports':[x['target_j5_128_row_support'] for x in identities]}))


if __name__=='__main__':main()
