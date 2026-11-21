#!/usr/bin/env python3
"""Exact low first-lift kernel and two j3 scalar-positive joint witnesses."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import (
    assemble_gate,BASE,BRANCHES)
import direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 as assembler
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j3_low_lift_exact_kernel_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_gate()
    assert len(rows)==1860 and all(len(row)==823 for row in rows)
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==735
    pivots={}
    for rowid in selected:
        work={i:value for i,value in enumerate(rows[rowid]) if value}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:
                factor=work[lead]
                pivots[lead]={i:value/factor for i,value in work.items()}
                break
            subtract(work,old,work[lead])
        else:raise AssertionError('modular-selected row lost exact rank')
    assert len(pivots)==735
    for rowid,row in enumerate(rows):
        work={i:value for i,value in enumerate(row) if value}
        while work:
            lead=min(work);old=pivots.get(lead)
            if old is None:raise AssertionError(('rational rank exceeds 735',rowid,lead))
            subtract(work,old,work[lead])
    free=[i for i in range(823) if i not in pivots]
    assert len(free)==88
    basis=[];responses=[]
    for chosen in free:
        vec=[Fraction(0)]*823;vec[chosen]=1
        for lead in sorted(pivots,reverse=True):
            vec[lead]=-sum(value*vec[i] for i,value in pivots[lead].items() if i!=lead)
        basis.append(vec)
        responses.append([sum(value*vec[i] for i,value in enumerate(row) if value)
                          for row in scalar])
    pair=next((i,j) for i in range(88) for j in range(i+1,88)
              if responses[i][0]*responses[j][1]-responses[i][1]*responses[j][0])
    det=responses[pair[0]][0]*responses[pair[1]][1]-responses[pair[0]][1]*responses[pair[1]][0]
    old_source=[tuple(x) for x in json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())['source_labels']]
    source=old_source+[(5,typ,branch,i) for typ,branch in BRANCHES
                       for i in range({'36':34,'84':47,'126':55}[typ])]
    old_corr=[tuple(x) for x in json.loads((BASE/'theta12_witness_first_lift_j123_gate_v1.json').read_text())['source_labels']]
    correction=old_corr+[(5,typ,branch,i) for typ,branch in BRANCHES
                         for i in range({'36':34,'84':47,'126':55}[typ])]
    assert len(source)==432 and len(correction)==391
    source_positions=[*range(249),*range(457,640)]
    correction_positions=[*range(249,457),*range(640,823)]
    witnesses=[]
    for choice in pair:
        vec=basis[choice]
        assert all(sum(value*vec[i] for i,value in enumerate(row) if value)==0
                   for row in rows)
        witnesses.append({'free_column':free[choice],
                          'source_support':[[list(source[i]),[vec[col].numerator,vec[col].denominator]]
                                            for i,col in enumerate(source_positions) if vec[col]],
                          'correction_support':[[list(correction[i]),[vec[col].numerator,vec[col].denominator]]
                                                for i,col in enumerate(correction_positions) if vec[col]],
                          'scalar_coordinates':[[x.numerator,x.denominator]
                                                for x in responses[choice]]})
    report={'schema':'direct-splitting-fourform330-theta12-j3-low-lift-exact-kernel-v1',
            'passed':True,'joint_columns':823,'symbol_rows':1200,
            'first_lift_rows_through_j4':660,'exact_rank':735,
            'kernel_dimension':88,'scalar_rank_on_kernel':2,
            'two_scalar_positive_witnesses':witnesses,
            'scalar_determinant':[det.numerator,det.denominator],
            'all_rows_exact_reduced_to_zero':True,
            'both_witnesses_all_rows_exact_verified':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__),Path(assembler.__file__)])},
            'boundary':'Exact joint witnesses only through first-lift j4. First-lift j5 and theta14 correction k6 remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':735,'kernel':88,'determinant':str(det),
                      'supports':[(len(x['source_support']),len(x['correction_support']))
                                  for x in witnesses]}))


if __name__=='__main__':main()
