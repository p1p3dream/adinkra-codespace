#!/usr/bin/env python3
"""Replay both displayed j3 low-first-lift witnesses on every gate row."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import assemble_gate,BASE,BRANCHES

IN=BASE/'theta12_j3_low_lift_exact_kernel_v1.json'
OUT=BASE/'theta12_j3_low_lift_independent_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipt=json.loads(IN.read_text())
    assert receipt['passed'] and receipt['exact_rank']==735
    rows,scalar,paths=assemble_gate()
    old_source=[tuple(x) for x in json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())['source_labels']]
    source=old_source+[(5,typ,branch,i) for typ,branch in BRANCHES
                       for i in range({'36':34,'84':47,'126':55}[typ])]
    old_corr=[tuple(x) for x in json.loads((BASE/'theta12_witness_first_lift_j123_gate_v1.json').read_text())['source_labels']]
    correction=old_corr+[(5,typ,branch,i) for typ,branch in BRANCHES
                         for i in range({'36':34,'84':47,'126':55}[typ])]
    source_pos={key:(i if i<249 else 457+i-249) for i,key in enumerate(source)}
    corr_pos={key:(249+i if i<208 else 640+i-208) for i,key in enumerate(correction)}
    assert len(source_pos)==432 and len(corr_pos)==391
    checked=[]
    for witness in receipt['two_scalar_positive_witnesses']:
        vector=[Fraction(0)]*823
        for label,value in witness['source_support']:
            col=source_pos[tuple(label)];assert not vector[col]
            vector[col]=Fraction(*value)
        for label,value in witness['correction_support']:
            col=corr_pos[tuple(label)];assert not vector[col]
            vector[col]=Fraction(*value)
        assert all(sum(x*vector[i] for i,x in enumerate(row) if x)==0 for row in rows)
        reading=[sum(x*vector[i] for i,x in enumerate(row) if x) for row in scalar]
        assert reading==[Fraction(*x) for x in witness['scalar_coordinates']]
        assert witness['source_support'] and witness['correction_support']
        checked.append({'source_terms':len(witness['source_support']),
                        'correction_terms':len(witness['correction_support']),
                        'scalar_coordinates':[[x.numerator,x.denominator] for x in reading]})
    det=Fraction(*receipt['scalar_determinant'])
    assert det==Fraction(*checked[0]['scalar_coordinates'][0])*Fraction(*checked[1]['scalar_coordinates'][1])-Fraction(*checked[0]['scalar_coordinates'][1])*Fraction(*checked[1]['scalar_coordinates'][0])
    assert det
    report={'schema':'direct-splitting-fourform330-theta12-j3-low-lift-independent-v1',
            'passed':True,'all_1860_rows_verified':True,'witnesses':checked,
            'scalar_determinant':[det.numerator,det.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set([*paths,IN])},
            'boundary':'Displayed exact low first-lift witnesses through target j4 only. Target j5 remains open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'witnesses':len(checked),'determinant':str(det)}))


if __name__=='__main__':main()
