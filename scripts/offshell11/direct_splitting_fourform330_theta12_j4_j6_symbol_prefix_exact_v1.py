#!/usr/bin/env python3
"""Two exact j4-scalar-positive witnesses after the grade-six symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_j6_symbol_prefix_mod_v1 import (
    assemble_symbol_prefix,BASE,BRANCHES)
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    modular_pivot_rows,subtract)

OUT=BASE/'theta12_j4_j6_symbol_prefix_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def labels():
    old_source=[tuple(x) for x in json.loads(
        (BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text()
    )['source_labels']]
    old_correction=[tuple(x) for x in json.loads(
        (BASE/'theta12_witness_first_lift_j123_gate_v1.json').read_text()
    )['source_labels']]
    assert len(old_source)==249 and len(old_correction)==208
    source5=[(5,typ,branch,i) for typ,branch in BRANCHES
             for i in range({'36':34,'84':47,'126':55}[typ])]
    correction5=list(source5)
    source6=[(6,typ,branch,i) for typ,branch in BRANCHES
             for i in range({'36':34,'84':51,'126':65}[typ])]
    correction6=[(6,typ,branch,i) for typ,branch in BRANCHES
                 for i in range({'36':50,'84':69,'126':70}[typ])]
    source7=[(7,typ,branch,i) for typ,branch in BRANCHES
             for i in range({'36':34,'84':47,'126':55}[typ])]
    assert (len(source5),len(source6),len(correction6))==(183,201,258)
    out=[None]*1465
    for start,kind,items in ((0,'leading',old_source),
                             (249,'correction',old_correction),
                             (457,'leading',source5),
                             (640,'correction',correction5),
                             (823,'leading',source6),
                             (1024,'correction',correction6),
                             (1282,'leading',source7)):
        for i,item in enumerate(items):out[start+i]=[kind,*item]
    assert all(out)
    return out


def main():
    rows,scalar,paths=assemble_symbol_prefix()
    assert len(rows)==2840 and all(len(row)==1465 for row in rows)
    assert [sum(bool(x) for x in row) for row in scalar][1::2]==[0,0]
    selected=modular_pivot_rows(rows,65521)
    assert len(selected)==1287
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
    assert len(pivots)==1287
    free=[i for i in range(1465) if i not in pivots]
    assert len(free)==178
    residuals=[]
    for row in (scalar[0],scalar[2]):
        work={i:value for i,value in enumerate(row) if value}
        while True:
            lead=next((i for i in sorted(work) if i in pivots),None)
            if lead is None:break
            subtract(work,pivots[lead],work[lead])
        assert all(i in free for i in work)
        residuals.append(work)
    pair=next((i,j) for i in free for j in free
              if i<j and residuals[0].get(i,0)*residuals[1].get(j,0)-
              residuals[0].get(j,0)*residuals[1].get(i,0))
    column_labels=labels()
    witnesses=[]
    for chosen in pair:
        vector=[Fraction(0)]*1465;vector[chosen]=1
        for lead in sorted(pivots,reverse=True):
            vector[lead]=-sum(value*vector[i] for i,value in pivots[lead].items()
                              if i!=lead)
        assert all(sum(value*vector[i] for i,value in enumerate(row) if value)==0
                   for row in rows)
        reading=[sum(value*vector[i] for i,value in enumerate(row) if value)
                 for row in scalar]
        assert reading[1]==reading[3]==0
        witnesses.append({'free_column':chosen,
                          'support':[[i,column_labels[i],
                                      [value.numerator,value.denominator]]
                                     for i,value in enumerate(vector) if value],
                          'scalar_real_coordinates':[[x.numerator,x.denominator]
                                                     for x in reading]})
    v,w=[x['scalar_real_coordinates'] for x in witnesses]
    det=Fraction(*v[0])*Fraction(*w[2])-Fraction(*v[2])*Fraction(*w[0])
    assert det
    report={'schema':'direct-splitting-fourform330-theta12-j4-j6-symbol-prefix-exact-v1',
            'passed':True,'selected_gate_rows':2840,'joint_columns':1465,
            'selected_exact_independent_rows':1287,
            'free_columns_from_selected_pivots':178,
            'scalar_rank_on_selected_kernel':2,
            'two_scalar_positive_witnesses':witnesses,
            'scalar_determinant':[det.numerator,det.denominator],
            'all_2840_rows_exact_zero_for_both':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Exact witnesses through the full j6 symbol but with first lift only through j5. The j6 first-lift rows may exclude them; no full first-lift existence claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[len(x['support']) for x in witnesses],
                      'determinant':str(det)}))


if __name__=='__main__':main()
