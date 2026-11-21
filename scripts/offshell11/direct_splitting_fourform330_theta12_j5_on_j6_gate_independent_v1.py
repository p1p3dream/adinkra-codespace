#!/usr/bin/env python3
"""Blockwise replay of exact j5 scalar witnesses and row relations."""
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j4_on_j5_gate_mod_v1 import (
    assemble_scalar,BASE,BRANCHES,OFFSETS6_SOURCE)
from direct_splitting_fourform330_theta12_j3_full_first_lift_j5_mod_v1 import (
    OFFSETS6_CORRECTION)

IN=BASE/'theta12_j5_on_j6_gate_exact_v1.json'
OUT=BASE/'theta12_j5_on_j6_gate_independent_v1.json'
OFFSETS5={'36':0,'84p':34,'84n':81,'126':128}
SOURCE7={'36':0,'84p':34,'84n':81,'126':128}
CORRECTION7={'36':0,'84p':51,'84n':124,'126':197}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact=json.loads(IN.read_text())
    assert exact['passed'] and exact['scalar_rank_on_exact_gate_kernel']==3
    vectors=[]
    for item in exact['three_scalar_positive_witnesses']:
        vector=[Fraction(0)]*1746
        for col,num,den in item['support']:
            assert not vector[col]
            vector[col]=Fraction(num,den)
        vectors.append(vector)
    gate_weights=[];scalar_weights=[]
    for item in exact['two_scalar_relations']:
        gate=[Fraction(0)]*3500;scalar=[Fraction(0)]*5
        for row,num,den in item['gate_terms']:gate[row]=Fraction(num,den)
        for coordinate,num,den in item['scalar_terms']:
            scalar[coordinate]=Fraction(num,den)
        gate_weights.append(gate);scalar_weights.append(scalar)
    old,_,paths=assemble_scalar()
    assert len(old)==2388 and all(len(row)==1282 for row in old)
    gate_residual=[[sum(value*vector[col] for col,value in enumerate(row) if value)
                    for row in old]+[Fraction(0)]*1112 for vector in vectors]
    relation_response=[[sum(weight[row]*old[row][col]
                            for row in range(2388) if weight[row] and old[row][col])
                        for col in range(1282)]+[Fraction(0)]*464
                       for weight in gate_weights]
    scalar_readings=[[Fraction(0)]*5 for _ in vectors]
    scalar_response=[[Fraction(0)]*1746 for _ in gate_weights]

    def add_gate(path,rowstart,colstart,count):
        data=json.loads(path.read_text());paths.append(path)
        assert data['passed'] and data['target_rows']==count
        for copy,values in enumerate(data['projected_values_rational_pairs']):
            col=colstart+copy
            for i,(re,im) in enumerate(values):
                real,imag=Fraction(*re),Fraction(*im)
                for n,vector in enumerate(vectors):
                    gate_residual[n][rowstart+2*i]+=vector[col]*real
                    gate_residual[n][rowstart+2*i+1]+=vector[col]*imag
                for n,weight in enumerate(gate_weights):
                    relation_response[n][col]+=(
                        weight[rowstart+2*i]*real+weight[rowstart+2*i+1]*imag)

    for target,rowstart,count in (('16',2388,96),('128',2580,130)):
        for _,branch in BRANCHES:
            for k,colstart in ((6,823+OFFSETS6_SOURCE[branch]),
                               (7,1282+SOURCE7[branch])):
                add_gate(BASE/f'theta12_symbol_k{k}_{branch}_j6_{target}_compact_v1.json',
                         rowstart,colstart,count)
    for target,rowstart,count in (('16',2840,136),('128',3112,194)):
        for _,branch in BRANCHES:
            for mode,k,colstart in (
                    ('momentum',6,823+OFFSETS6_SOURCE[branch]),
                    ('correction',6,1024+OFFSETS6_CORRECTION[branch]),
                    ('correction',7,1465+CORRECTION7[branch])):
                degree=12 if mode=='momentum' else 14
                add_gate(BASE/f'theta{degree}_{mode}_k{k}_{branch}_j6_{target}_compact_v1.json',
                         rowstart,colstart,count)
    assert all(not any(row) for row in gate_residual)

    for k in (5,6,7):
        for _,branch in BRANCHES:
            start={5:457+OFFSETS5[branch],
                   6:823+OFFSETS6_SOURCE[branch],
                   7:1282+SOURCE7[branch]}[k]
            path=BASE/f'theta12_j5_scalar_source_k{k}_{branch}_v1.json'
            data=json.loads(path.read_text());paths.append(path)
            assert data['passed'] and data['target_radical_degree']==5
            for copy,values in enumerate(data['scalar_pivot_values_rational_pairs']):
                col=start+copy
                for i,(re,im) in enumerate(values):
                    real,imag=Fraction(*re),Fraction(*im)
                    assert not imag
                    for n,vector in enumerate(vectors):
                        scalar_readings[n][i]+=vector[col]*real
                    for n,weight in enumerate(scalar_weights):
                        scalar_response[n][col]+=weight[i]*real
    assert relation_response==scalar_response
    assert scalar_readings==[
        [Fraction(*entry) for entry in item['scalar_real_coordinates']]
        for item in exact['three_scalar_positive_witnesses']]
    report={'schema':'direct-splitting-fourform330-theta12-j5-on-j6-gate-independent-v1',
            'passed':True,'gate_rows_replayed':3500,'joint_columns_replayed':1746,
            'witnesses_checked':3,'scalar_relations_checked':2,
            'all_gate_blocks_zero_for_witnesses':True,
            'all_column_blocks_equal_for_relations':True,
            'all_scalar_readings_equal':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,IN,Path(__file__)])},
            'boundary':'Independent blockwise replay of a necessary target-grade-six gate. Target grade seven and full first-lift existence remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'witnesses':3,'relations':2,'columns':1746}))


if __name__=='__main__':main()
