#!/usr/bin/env python3
"""Blockwise replay of two j4 scalar witnesses through the grade-six symbol."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j3_full_p0_low_lift_mod_v1 import (
    assemble_gate,BASE,BRANCHES,OFFSETS)

IN=BASE/'theta12_j4_j6_symbol_prefix_exact_v1.json'
OUT=BASE/'theta12_j4_j6_symbol_prefix_replay_v1.json'
SOURCE6={'36':0,'84p':34,'84n':85,'126':136}
CORRECTION6={'36':0,'84p':50,'84n':119,'126':188}
SOURCE7={'36':0,'84p':34,'84n':81,'126':128}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed'] and len(exact['two_scalar_positive_witnesses'])==2
    low,_,paths=assemble_gate()
    old=json.loads((BASE/'theta12_j0123_42term_joint_36_84p_84n_126.json').read_text())
    source4={tuple(label):i for i,label in enumerate(old['source_labels'])}
    assert len(source4)==249
    checked=[]
    for witness in exact['two_scalar_positive_witnesses']:
        vector=[Fraction(0)]*1465
        for col,label,value in witness['support']:
            assert not vector[col]
            vector[col]=Fraction(*value)
        residual=[sum(row[col]*vector[col] for col in range(823) if vector[col] and row[col])
                  for row in low]+[Fraction(0)]*980
        scalar=[Fraction(0)]*4
        for target,symbol_start,first_start,symbol_count,lift_count in (
                ('16',748,1860,96,104),('128',940,2068,130,160)):
            for _,branch in BRANCHES:
                source_path=BASE/f'theta12_adjoint_k6_{branch}_j5_{target}.json'
                data=json.loads(source_path.read_text());paths.append(source_path)
                for copy,values in enumerate(data['projected_d0_values_rational_pairs']):
                    factor=vector[823+SOURCE6[branch]+copy]
                    if not factor:continue
                    assert len(values)==symbol_count
                    for i,(re,im) in enumerate(values):
                        residual[symbol_start+2*i]+=factor*Fraction(*re)
                        residual[symbol_start+2*i+1]+=factor*Fraction(*im)
                for mode,k,start in (('momentum',5,457+OFFSETS[branch]),
                                     ('correction',5,640+OFFSETS[branch]),
                                     ('correction',6,1024+CORRECTION6[branch])):
                    degree=12 if mode=='momentum' else 14
                    path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j5_{target}_compact_v1.json'
                    data=json.loads(path.read_text());paths.append(path)
                    assert data['passed'] and data['target_rows']==lift_count
                    for copy,values in enumerate(data['projected_values_rational_pairs']):
                        factor=vector[start+copy]
                        if not factor:continue
                        for i,(re,im) in enumerate(values):
                            residual[first_start+2*i]+=factor*Fraction(*re)
                            residual[first_start+2*i+1]+=factor*Fraction(*im)
        for target,start,count in (('16',2388,96),('128',2580,130)):
            for _,branch in BRANCHES:
                for k,colstart in ((6,823+SOURCE6[branch]),
                                   (7,1282+SOURCE7[branch])):
                    path=BASE/f'theta12_symbol_k{k}_{branch}_j6_{target}_compact_v1.json'
                    data=json.loads(path.read_text());paths.append(path)
                    assert data['passed'] and data['target_rows']==count
                    for copy,values in enumerate(data['projected_values_rational_pairs']):
                        factor=vector[colstart+copy]
                        if not factor:continue
                        for i,(re,im) in enumerate(values):
                            residual[start+2*i]+=factor*Fraction(*re)
                            residual[start+2*i+1]+=factor*Fraction(*im)
        assert not any(residual)
        for k in (4,5,6):
            for typ,branch in BRANCHES:
                path=BASE/f'theta12_j4_scalar_source_k{k}_{branch}_v1.json'
                data=json.loads(path.read_text());paths.append(path)
                for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                    col=(source4[k,typ,branch,copy] if k==4 else
                         457+OFFSETS[branch]+copy if k==5 else
                         823+SOURCE6[branch]+copy)
                    factor=vector[col]
                    if not factor:continue
                    for i,(re,im) in enumerate(values):
                        scalar[2*i]+=factor*Fraction(*re)
                        scalar[2*i+1]+=factor*Fraction(*im)
        expected=[Fraction(*x) for x in witness['scalar_real_coordinates']]
        assert scalar==expected
        checked.append({'support':sum(bool(x) for x in vector),
                        'all_2840_rows_exact_zero':True,
                        'scalar_real_coordinates':[[x.numerator,x.denominator]
                                                   for x in scalar]})
    a,b=[x['scalar_real_coordinates'] for x in checked]
    determinant=Fraction(*a[0])*Fraction(*b[2])-Fraction(*a[2])*Fraction(*b[0])
    assert determinant==Fraction(*exact['scalar_determinant']) and determinant
    report={'schema':'direct-splitting-fourform330-theta12-j4-j6-symbol-prefix-replay-v1',
            'passed':True,'witnesses':checked,'rows_replayed':2840,
            'scalar_determinant':[determinant.numerator,determinant.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Exact blockwise replay through the full j6 symbol. The j6 first-lift equations remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[x['support'] for x in checked],
                      'determinant':str(determinant)}))


if __name__=='__main__':main()
