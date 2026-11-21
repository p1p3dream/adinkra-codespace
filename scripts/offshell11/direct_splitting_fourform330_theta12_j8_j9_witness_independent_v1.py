#!/usr/bin/env python3
"""Blockwise replay of the grade-eight scalar-positive first-lift witness."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j7_full_first_lift_j8_mod_v1 import (
    assemble_j8,BASE,BRANCHES)

IN=BASE/'theta12_j8_j9_exact_witness_v1.json'
OUT=BASE/'theta12_j8_j9_witness_independent_v1.json'
SOURCE8={'36':0,'84p':50,'84n':119,'126':188}
SOURCE9={'36':0,'84p':15,'84n':35,'126':55}
SOURCE10={'36':0,'84p':5,'84n':13,'126':21}
CORRECTION9={'36':0,'84p':34,'84n':81,'126':128}
CORRECTION10={'36':0,'84p':24,'84n':56,'126':88}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_block(residual,vector,path,rowstart,colstart,count):
    data=json.loads(path.read_text())
    assert data['passed'] and data['target_rows']==count
    for copy,values in enumerate(data['projected_values_rational_pairs']):
        coefficient=vector[colstart+copy]
        if not coefficient:continue
        for i,(re,im) in enumerate(values):
            residual[rowstart+2*i]+=coefficient*Fraction(*re)
            residual[rowstart+2*i+1]+=coefficient*Fraction(*im)


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed'] and exact['gate_rows']==5752
    vector=[Fraction(0)]*2544
    for col,numerator,denominator in exact['witness_support']:
        assert not vector[col]
        vector[col]=Fraction(numerator,denominator)
    old,_,paths=assemble_j8()
    assert len(old)==5276 and all(len(row)==2394 for row in old)
    old_residual=[sum(value*vector[col] for col,value in enumerate(row)
                      if value and vector[col]) for row in old]
    assert not any(old_residual)
    symbol=[Fraction(0)]*120
    for target,rowstart,count in (('16',0,28),('128',56,32)):
        for _,branch in BRANCHES:
            for k,colstart in ((9,2133+SOURCE9[branch]),
                               (10,2394+SOURCE10[branch])):
                path=BASE/f'theta12_symbol_k{k}_{branch}_j9_{target}_compact_v1.json'
                paths.append(path)
                add_block(symbol,vector,path,rowstart,colstart,count)
    assert not any(symbol)
    lift=[Fraction(0)]*356
    for target,rowstart,count in (('16',0,72),('128',144,106)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',9,2133+SOURCE9[branch]),
                    ('correction',9,2211+CORRECTION9[branch]),
                    ('correction',10,2426+CORRECTION10[branch])):
                degree=12 if mode=='momentum' else 14
                path=BASE/f'theta{degree}_{mode}_k{k}_{branch}_j9_{target}_compact_v1.json'
                paths.append(path)
                add_block(lift,vector,path,rowstart,colstart,count)
    assert not any(lift)
    scalar=imag=Fraction(0)
    for k,source in ((8,SOURCE8),(9,SOURCE9),(10,SOURCE10)):
        for _,branch in BRANCHES:
            colstart={8:1746,9:2133,10:2394}[k]+source[branch]
            path=BASE/f'theta12_j8_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==8
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                coefficient=vector[colstart+copy]
                scalar+=coefficient*Fraction(*re)
                imag+=coefficient*Fraction(*im)
    assert imag==0 and scalar==Fraction(*exact['scalar_real_reading']) and scalar
    report={'schema':'direct-splitting-fourform330-theta12-j8-j9-witness-independent-v1',
            'passed':True,'old_gate_rows_replayed':5276,
            'new_symbol_rows_replayed':120,'new_lift_rows_replayed':356,
            'all_5752_rows_exact_zero':True,
            'scalar_real_reading':[scalar.numerator,scalar.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of a scalar-positive witness only through target grade nine. Later equations and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'rows':5752,
                      'reading':str(scalar)}))


if __name__=='__main__':main()
