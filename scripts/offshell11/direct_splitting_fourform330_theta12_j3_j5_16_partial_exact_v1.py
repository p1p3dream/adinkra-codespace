#!/usr/bin/env python3
"""Exact j3 scalar row identities before theta14 k6 correction columns."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_j5_16_partial_triage_v1 import (
    assemble_partial,BASE)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j3_j5_16_partial_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_partial()
    assert len(rows)==2068 and all(len(row)==823 for row in rows)
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==788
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
    assert len(pivots)==788
    identities=[]
    for coordinate,row in enumerate(scalar):
        work={i:value for i,value in enumerate(row) if value}
        owner={2068+coordinate:Fraction(1)}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:raise AssertionError(('scalar not in selected rowspace',coordinate,lead))
            pivot,expression=old
            factor=work[lead]
            subtract(work,pivot,factor)
            subtract(owner,expression,factor)
        assert owner.pop(2068+coordinate)==1
        relation={i:-value for i,value in owner.items() if value}
        assert relation and all(
            sum(value*rows[i][col] for i,value in relation.items())==row[col]
            for col in range(823))
        identities.append({'scalar_coordinate':coordinate,
                           'support':len(relation),
                           'target_j5_16_row_support':sum(i>=1860 for i in relation),
                           'terms':[[i,value.numerator,value.denominator]
                                    for i,value in sorted(relation.items())]})
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-16-partial-exact-v1',
            'passed':True,'source_and_correction_columns':823,
            'selected_exact_independent_rows':788,
            'two_scalar_row_identities':identities,
            'both_identities_all_823_columns_exact_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Exact identities before theta14 k6 corrections. They are not yet full first-lift no-go certificates.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identity_supports':[x['support'] for x in identities],
                      'j5_16_supports':[x['target_j5_16_row_support'] for x in identities]}))


if __name__=='__main__':main()
