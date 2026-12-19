#!/usr/bin/env python3
"""Blockwise replay of the complete first-lift grade-eight scalar witness."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_on_j11_gate_mod_v1 import (
    assemble_j11,BASE,BRANCHES,SOURCE8,SOURCE9,SOURCE10)

IN=BASE/'theta12_j8_final_lift_exact_witness_v1.json'
OUT=BASE/'theta12_j8_final_lift_independent_v1.json'
CORRECTION12={'36':0,'84p':6,'84n':13,'126':20}
CORRECTION13={'36':0,'84p':2,'84n':4,'126':6}
CORRECTION14={'36':0,'84p':1,'84n':2}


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
    assert exact['passed'] and exact['gate_rows']==6100
    vector=[Fraction(0)]*2647
    for col,numerator,denominator in exact['witness_support']:
        assert not vector[col]
        vector[col]=Fraction(numerator,denominator)
    old,_,paths=assemble_j11()
    assert len(old)==6072 and all(len(row)==2636 for row in old)
    old_residual=[sum(value*vector[col] for col,value in enumerate(row)
                      if value and vector[col]) for row in old]
    assert not any(old_residual)
    lift12=[Fraction(0)]*24
    for target,rowstart,count in (('16',0,4),('128',8,8)):
        path=BASE/f'theta12_momentum_k12_126_j12_{target}_compact_v1.json'
        paths.append(path)
        add_block(lift12,vector,path,rowstart,2610,count)
        for _,branch in BRANCHES:
            for k,colstart in ((12,2611+CORRECTION12[branch]),
                               (13,2636+CORRECTION13[branch])):
                path=BASE/f'theta14_correction_k{k}_{branch}_j12_{target}_compact_v1.json'
                paths.append(path)
                add_block(lift12,vector,path,rowstart,colstart,count)
    assert not any(lift12)
    lift13=[Fraction(0)]*4
    for _,branch in BRANCHES:
        path=BASE/f'theta14_correction_k13_{branch}_j13_128_compact_v1.json'
        paths.append(path)
        add_block(lift13,vector,path,0,2636+CORRECTION13[branch],2)
        if branch!='126':
            path=BASE/f'theta14_correction_k14_{branch}_j13_128_compact_v1.json'
            paths.append(path)
            add_block(lift13,vector,path,0,2644+CORRECTION14[branch],2)
    assert not any(lift13)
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
    report={'schema':'direct-splitting-fourform330-theta12-j8-final-lift-independent-v1',
            'passed':True,'old_gate_rows_replayed':6072,
            'final_lift_rows_replayed':28,'all_6100_rows_exact_zero':True,
            'scalar_real_reading':[scalar.numerator,scalar.denominator],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of a scalar-positive witness through every target grade of the first lift. Higher momentum orders and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'rows':6100,'reading':str(scalar)}))


if __name__=='__main__':main()
