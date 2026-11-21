#!/usr/bin/env python3
"""Independent replay of both exact j3 scalar-positive zero-momentum symbols."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j2_first_lift_j4_exact_v1 import (
    assemble_exact,BASE,BRANCHES,OFFSETS)

IN=BASE/'theta12_j3_p0_two_scalar_witnesses_v1.json'
OUT=BASE/'theta12_j3_p0_witness_independent_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    report=json.loads(IN.read_text())
    assert report['passed'] and report['source_columns']==432
    joint,_,paths=assemble_exact()
    assert len(joint)==1408
    low=[row[:249]+row[457:640] for row in joint[:392]]
    fourth=[row[:249]+row[457:640] for row in joint[696:1052]]
    source=[tuple(x) for x in json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())['source_labels']]
    source += [(5,typ,branch,i) for typ,branch in BRANCHES
               for i in range({'36':34,'84':47,'126':55}[typ])]
    index={key:i for i,key in enumerate(source)}
    assert len(index)==432
    j5=[[Fraction(0)]*432 for _ in range(452)]
    for _,branch in BRANCHES:
        for target_type,start,n in (('16',0,96),('128',192,130)):
            path=BASE/f'theta12_adjoint_k5_{branch}_j5_{target_type}.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                col=249+OFFSETS[branch]+copy
                for i,(re,im) in enumerate(values):
                    j5[start+2*i][col]=Fraction(*re)
                    j5[start+2*i+1][col]=Fraction(*im)
    scalars=[[Fraction(0)]*432 for _ in range(2)]
    for k in (3,4,5):
        for typ,branch in BRANCHES:
            path=BASE/f'theta12_j3_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                col=index[k,typ,branch,copy]
                for coordinate,(re,im) in enumerate(values):
                    assert Fraction(*im)==0
                    scalars[coordinate][col]=Fraction(*re)
    verified=[]
    for witness in report['two_independent_scalar_witnesses']:
        vec=[Fraction(0)]*432
        for label,value in witness['source_support']:
            col=index[tuple(label)]
            assert not vec[col]
            vec[col]=Fraction(*value)
        for rows in (low,fourth,j5):
            assert all(sum(x*vec[i] for i,x in enumerate(row) if x)==0
                       for row in rows)
        values=[sum(x*vec[i] for i,x in enumerate(row) if x) for row in scalars]
        assert values==[Fraction(*x) for x in witness['scalar_coordinates']]
        verified.append({'source_support':sum(bool(x) for x in vec),
                         'scalar_coordinates':[[x.numerator,x.denominator] for x in values]})
    det=Fraction(*report['two_witness_scalar_determinant'])
    assert det and det==Fraction(*verified[0]['scalar_coordinates'][0])*Fraction(*verified[1]['scalar_coordinates'][1])-Fraction(*verified[0]['scalar_coordinates'][1])*Fraction(*verified[1]['scalar_coordinates'][0])
    audit={'schema':'direct-splitting-fourform330-theta12-j3-p0-witness-independent-v1',
           'passed':True,'source_columns':432,'symbol_rows_verified':1200,
           'witnesses':verified,'nonzero_scalar_determinant':[det.numerator,det.denominator],
           'bindings':{str(path.relative_to(ROOT)):sha(path) for path in set([*paths,IN])},
           'boundary':'Independent whole-symbol replay only. Momentum-dependent first lift remains open.'}
    OUT.write_text(json.dumps(audit,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'witnesses':len(verified),'determinant':str(det)}))


if __name__=='__main__':main()
