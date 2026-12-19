#!/usr/bin/env python3
"""Exact final first-lift target and correction bases by factor swap."""
import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    MAGIC,read_compact,columns_at_weight,SOURCE_TYPES,TARGET_TYPES)
from direct_splitting_fourform330_theta12_j8_family_swap_v1 import raising_residual

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta12_character_preflight_v1.json'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(12,13))
    parser.add_argument('degree',type=int,choices=(13,14))
    parser.add_argument('label')
    args=parser.parse_args();degree=args.degree;label=args.label;j=args.j
    new_k=j if degree==13 else j+1
    old_k=degree-new_k
    part='theta13_first_lift_target' if degree==13 else 'theta14_correction_source'
    weights=SOURCE_TYPES if degree==14 else TARGET_TYPES
    assert label in weights
    old_path=BASE/f'theta{degree}_first_lift_highest_k{old_k}_{label}_v1.json'
    old=json.loads(old_path.read_text())
    char=json.loads(CHAR.read_text())
    expected=char['radical_graded_counts'][part][new_k][label]
    assert old['passed'] and old['multiplicity']==expected
    assert old['radical_degree']==old_k
    columns=columns_at_weight(degree,new_k,weights[label])
    assert len(columns)==old['weight_columns']
    lookup={key:i for i,key in enumerate(columns)}
    bound=[old_path,CHAR,Path(__file__)]
    seeds=old['basis']
    basis=[]
    for seed in seeds:
        vector=[0]*len(columns)
        for radical,active,coefficient in seed:
            col=lookup[tuple(active),tuple(radical)]
            assert not vector[col]
            vector[col]=coefficient
        basis.append(vector)
    supports=[sum(bool(x) for x in vector) for vector in basis]
    old_supports=old.get('support_sizes')
    if old_supports is not None:assert supports==old_supports
    residual=[]
    for index,vector in enumerate(basis):
        value=raising_residual(columns,vector)
        assert value==0,(index,value)
        residual.append(value)
        if (index+1)%10==0:print('exact raising',degree,label,index+1,flush=True)
    maximum=max(abs(x) for vector in basis for x in vector)
    assert maximum<(1<<31)
    out=BASE/f'theta{degree}_first_lift_highest_compact_k{new_k}_{label}_v1.json'
    binary=out.with_suffix('.bin')
    with binary.open('wb') as handle:
        handle.write(struct.pack('<8sIIIII',MAGIC,1,degree,new_k,len(columns),expected))
        for vector in basis:
            handle.write(struct.pack(f'<{len(columns)}i',*vector))
    assert read_compact(binary)['vectors']==[tuple(vector) for vector in basis]
    report={'schema':'direct-splitting-fourform330-theta12-j12-j13-family-swap-v1',
            'passed':True,'degree':degree,'radical_degree':new_k,'type':label,
            'target_radical_degree':j,
            'weight_columns':len(columns),'raising_rows':old['raising_rows'],
            'rank':old['rank'],'multiplicity':expected,
            'support_sizes':supports,'max_integer_coefficient':maximum,
            'factor_swap_is_permutation':True,
            'exact_raising_residuals':residual,
            'basis_binary':str(binary.relative_to(ROOT)),
            'basis_binary_sha256':sha(binary),
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in bound},
            'boundary':'Complete exact abstract highest basis by invertible exterior-factor swap and character equality. Physical pairing, source image and first lift remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'degree':degree,'type':label,
                      'multiplicity':expected}),flush=True)


if __name__=='__main__':main()
