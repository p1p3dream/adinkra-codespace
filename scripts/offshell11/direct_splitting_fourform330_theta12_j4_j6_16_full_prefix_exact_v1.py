#!/usr/bin/env python3
"""Exact scalar row identities for complete j6 type16 first-lift prefix."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_j6_16_full_prefix_mod_v1 import (
    assemble_symbol_prefix,BASE,BRANCHES,CORRECTION7)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_SOURCE,OFFSETS6_CORRECTION)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j4_j6_16_full_prefix_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def assemble():
    old,scalar,paths=assemble_symbol_prefix()
    rows=[row+[Fraction(0)]*281 for row in old]
    lift=[[Fraction(0)]*1746 for _ in range(272)]
    for _,branch in BRANCHES:
        for mode,k,start in (('momentum',6,823+OFFSETS6_SOURCE[branch]),
                             ('correction',6,1024+OFFSETS6_CORRECTION[branch]),
                             ('correction',7,1465+CORRECTION7[branch])):
            degree=12 if mode=='momentum' else 14
            path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j6_16_compact_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_rows']==136
            for copy,values in enumerate(data['projected_values_rational_pairs']):
                for i,(re,im) in enumerate(values):
                    lift[2*i][start+copy]=Fraction(*re)
                    lift[2*i+1][start+copy]=Fraction(*im)
    rows.extend(lift)
    scalar=[row+[Fraction(0)]*281 for row in scalar]
    assert len(rows)==3112 and all(len(row)==1746 for row in rows)
    return rows,scalar,paths


def main():
    rows,scalar,paths=assemble()
    assert all(not any(scalar[i]) for i in (1,3))
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==1396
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
    assert len(pivots)==1396
    identities=[]
    for coordinate in (0,2):
        row=scalar[coordinate]
        work={i:value for i,value in enumerate(row) if value}
        owner={3112+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                raise AssertionError(('scalar not in exact rowspace',coordinate,lead))
            pivot,expression=old
            factor=work[lead]
            subtract(work,pivot,factor)
            subtract(owner,expression,factor)
        assert owner.pop(3112+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation and all(
            sum(value*rows[i][col] for i,value in relation.items())==row[col]
            for col in range(1746))
        identities.append({'scalar_coordinate':coordinate,
                           'support':len(relation),
                           'target_j6_16_row_support':sum(i>=2840 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
    report={'schema':'direct-splitting-fourform330-theta12-j4-j6-16-full-prefix-exact-v1',
            'passed':True,'leading_source_columns':816,'correction_columns':930,
            'selected_gate_rows':3112,'selected_exact_independent_rows':1396,
            'two_scalar_row_identities':identities,
            'both_identities_all_1746_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Exact no-scalar certificate for fixed-null-momentum strict fourform330 theta12 leading and theta14 correction j4 scalar first-lift system, using all source/correction sectors that reach target j<=6 and only target j6 type16. This is not universal irreducibility, all-parent nonexistence, or off-shell supergravity.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[x['support'] for x in identities],
                      'j6_16_supports':[x['target_j6_16_row_support'] for x in identities]}))


if __name__=='__main__':main()
