#!/usr/bin/env python3
"""Exact rank-three grade-five scalar survival on the target-grade-six gate."""
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j5_on_j6_gate_mod_v1 import (
    assemble_j5,BASE)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j5_on_j6_gate_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(matrix):
    return (matrix[0][0]*(matrix[1][1]*matrix[2][2]-matrix[1][2]*matrix[2][1])
            -matrix[0][1]*(matrix[1][0]*matrix[2][2]-matrix[1][2]*matrix[2][0])
            +matrix[0][2]*(matrix[1][0]*matrix[2][1]-matrix[1][1]*matrix[2][0]))


def main():
    rows,scalar,paths=assemble_j5()
    assert len(rows)==3500 and all(len(row)==1746 for row in rows)
    assert all(not any(scalar[i]) for i in (1,3,5,7,9))
    real=[scalar[i] for i in (0,2,4,6,8)]
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==1574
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
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        else:raise AssertionError('selected row lost exact rank')
    assert len(pivots)==1574
    quotient={};identities=[]
    for coordinate,row in enumerate(real):
        work={i:value for i,value in enumerate(row) if value}
        owner={3500+coordinate:Fraction(1)}
        while True:
            lead=next((i for i in sorted(work) if i in pivots),None)
            if lead is None:break
            pivot,expression=pivots[lead];factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        assert all(i not in pivots for i in work)
        while work:
            lead=min(work);old=quotient.get(lead)
            if old is None:
                factor=work[lead]
                quotient[lead]=({i:value/factor for i,value in work.items()},
                                {i:value/factor for i,value in owner.items()})
                break
            pivot,expression=old;factor=work[lead]
            subtract(work,pivot,factor);subtract(owner,expression,factor)
        else:
            scalar_terms={i-3500:value for i,value in owner.items() if i>=3500 and value}
            gate_terms={i:-value for i,value in owner.items() if i<3500 and value}
            assert scalar_terms.get(coordinate)==1 and gate_terms
            assert all(sum(value*real[i][col] for i,value in scalar_terms.items())==
                       sum(value*rows[i][col] for i,value in gate_terms.items())
                       for col in range(1746))
            identities.append({'scalar_terms':[[i,v.numerator,v.denominator]
                                               for i,v in sorted(scalar_terms.items())],
                               'gate_support':len(gate_terms),
                               'gate_terms':[[i,v.numerator,v.denominator]
                                             for i,v in sorted(gate_terms.items())]})
    assert len(quotient)==3 and len(identities)==2
    free=[i for i in range(1746) if i not in pivots]
    assert len(free)==172
    chosen=list(quotient)
    assert all(i in free for i in chosen)
    witnesses=[]
    for freecol in chosen:
        vector=[Fraction(0)]*1746;vector[freecol]=1
        for lead in sorted(pivots,reverse=True):
            pivot,_=pivots[lead]
            vector[lead]=-sum(value*vector[i] for i,value in pivot.items() if i!=lead)
        assert all(sum(value*vector[i] for i,value in enumerate(row) if value)==0
                   for row in rows)
        readings=[sum(value*vector[i] for i,value in enumerate(row) if value)
                  for row in real]
        witnesses.append({'free_column':freecol,
                          'support':[[i,v.numerator,v.denominator]
                                     for i,v in enumerate(vector) if v],
                          'scalar_real_coordinates':[[v.numerator,v.denominator]
                                                     for v in readings]})
    minor=next(((indices,det) for indices in itertools.combinations(range(5),3)
                if (det:=determinant3([[Fraction(*w['scalar_real_coordinates'][i])
                                       for w in witnesses] for i in indices]))),None)
    assert minor is not None
    report={'schema':'direct-splitting-fourform330-theta12-j5-on-j6-gate-exact-v1',
            'passed':True,'gate_rows':3500,'joint_columns':1746,
            'selected_exact_independent_gate_rows':1574,
            'scalar_rank_on_exact_gate_kernel':3,
            'two_scalar_relations':identities,
            'three_scalar_positive_witnesses':witnesses,
            'nonzero_minor_scalar_coordinates':list(minor[0]),
            'nonzero_minor_determinant':[minor[1].numerator,minor[1].denominator],
            'all_gate_rows_and_scalar_relations_checked_exactly':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Exact rank-three scalar survival only through target grade six in the fixed-null-momentum strict parent. Target grade seven, grade-eight corrections, higher momentum, other parents and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'relation_supports':[x['gate_support'] for x in identities],
                      'witness_supports':[len(x['support']) for x in witnesses],
                      'minor':str(minor[1])}))


if __name__=='__main__':main()
