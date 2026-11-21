#!/usr/bin/env python3
"""Blockwise replay of the grade-eight scalar second-order identity."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j8_on_j11_gate_mod_v1 import (
    assemble_j11,BASE,BRANCHES,SOURCE8,SOURCE9,SOURCE10)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import OFFSETS6_CORRECTION
from direct_splitting_fourform330_theta12_j4_full_first_lift_j6_mod_v1 import CORRECTION7

IN=BASE/'theta12_j8_second_j6_full_exact_compact_v1.json'
OUT=BASE/'theta12_j8_second_j6_full_independent_v1.json'
CORRECTION12={'36':0,'84p':6,'84n':13,'126':20}
CORRECTION13={'36':0,'84p':2,'84n':4,'126':6}
CORRECTION14={'36':0,'84p':1,'84n':2}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_block(response,weights,path,rowstart,colstart,count,key):
    data=json.loads(path.read_text());assert data['passed']
    assert data.get('target_rows',data.get('target_rows_complex'))==count
    for copy,values in enumerate(data[key]):
        value=Fraction(0)
        for i,(re,im) in enumerate(values):
            value+=(weights[rowstart+2*i]*Fraction(*re)+
                    weights[rowstart+2*i+1]*Fraction(*im))
        response[colstart+copy]+=value


def main():
    exact=json.loads(IN.read_text());assert exact['passed']
    identity=exact['scalar_row_identity']
    assert identity['scalar_coordinate']==0
    selected=exact['selected_first_lift_row_ids'];assert len(selected)==2566
    first_weights=[Fraction(0)]*6100
    second_weights=[Fraction(0)]*660
    for row,n,d in identity['terms']:
        if row<2566:
            original=selected[row];assert not first_weights[original]
            first_weights[original]=Fraction(n,d)
        else:
            original=row-2566;assert not second_weights[original]
            second_weights[original]=Fraction(n,d)
    response=[Fraction(0)]*2928
    old,_,paths=assemble_j11()
    assert len(old)==6072 and len(old[0])==2636
    for rowid,weight in enumerate(first_weights[:6072]):
        if not weight:continue
        for col,value in enumerate(old[rowid]):
            if value:response[col]+=weight*value
    for target,start,count in (('16',0,4),('128',8,8)):
        path=BASE/f'theta12_momentum_k12_126_j12_{target}_compact_v1.json'
        paths.append(path)
        add_block(response,first_weights,path,6072+start,2610,count,
                  'projected_values_rational_pairs')
        for _,branch in BRANCHES:
            for k,colstart in ((12,2611+CORRECTION12[branch]),
                               (13,2636+CORRECTION13[branch])):
                path=BASE/f'theta14_correction_k{k}_{branch}_j12_{target}_compact_v1.json'
                paths.append(path)
                add_block(response,first_weights,path,6072+start,colstart,count,
                          'projected_values_rational_pairs')
    for _,branch in BRANCHES:
        path=BASE/f'theta14_correction_k13_{branch}_j13_128_compact_v1.json'
        paths.append(path)
        add_block(response,first_weights,path,6096,2636+CORRECTION13[branch],2,
                  'projected_values_rational_pairs')
        if branch!='126':
            path=BASE/f'theta14_correction_k14_{branch}_j13_128_compact_v1.json'
            paths.append(path)
            add_block(response,first_weights,path,6096,2644+CORRECTION14[branch],2,
                      'projected_values_rational_pairs')
    for _,branch in BRANCHES:
        for target,start,count in (('16',0,136),('128',272,194)):
            path=BASE/f'theta14_momentum_k6_{branch}_j6_{target}_second_v1.json'
            paths.append(path)
            add_block(response,second_weights,path,start,
                      1024+OFFSETS6_CORRECTION[branch],count,
                      'projected_d1_values_rational_pairs')
            version=2 if branch=='126' else 1
            path=BASE/f'theta16_correction_k7_{branch}_j6_{target}_hodge_v{version}.json'
            paths.append(path)
            add_block(response,second_weights,path,start,
                      2647+CORRECTION7[branch],count,
                      'projected_d0_values_rational_pairs')
    scalar=[Fraction(0)]*2928;imag=[Fraction(0)]*2928
    for k,source in ((8,SOURCE8),(9,SOURCE9),(10,SOURCE10)):
        for _,branch in BRANCHES:
            colstart={8:1746,9:2133,10:2394}[k]+source[branch]
            path=BASE/f'theta12_j8_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==8
            for copy,(re,im) in enumerate(data['scalar_pivot_values_rational_pairs']):
                scalar[colstart+copy]=Fraction(*re)
                imag[colstart+copy]=Fraction(*im)
    assert not any(imag) and any(scalar)
    assert response==scalar
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-full-independent-v1',
            'passed':True,'columns_replayed':2928,
            'first_lift_rows_mapped':6100,'second_order_rows_mapped':660,
            'identity_support':len(identity['terms']),
            'all_columns_exact_equal':True,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise exact replay of one strict-parent grade-eight scalar identity on the full grade-six second-order necessary gate. Changed parents and unrestricted irreducibility remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'columns':2928,'support':len(identity['terms'])}))


if __name__=='__main__':main()
