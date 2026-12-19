#!/usr/bin/env python3
"""Export exact Spin9 highest matrices for the theta12 first-lift gate."""
import argparse
import hashlib
import itertools
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel,add
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_higher_character import TARGETS as SOURCE_TYPES

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_character_preflight_v1.json'
TARGET_TYPES={'16':(1,1,1,1),'128':(3,1,1,1)}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def build(degree,k,weight):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),degree-k):
        key=tuple(sum(spin.sw(i)[axis] for i in indices) for axis in range(4))
        active[key].append(indices)
    columns=[]
    for radical in itertools.combinations(range(16),k):
        weight_r=tuple(sum(spin.sw(i)[axis] for i in radical) for axis in range(4))
        need=tuple(weight[axis]-weight_r[axis] for axis in range(4))
        columns.extend((radical,indices) for indices in active.get(need,()))
    rows=defaultdict(dict)
    for col,(radical,active_word) in enumerate(columns):
        for root in range(4):
            for factor,items in enumerate((radical,active_word)):
                for slot,old in enumerate(items):
                    moved=spin.spin_raise(old,root)
                    if moved is None:continue
                    changed=items[:slot]+(moved,)+items[slot+1:]
                    orientation=sign(changed)
                    if not orientation:continue
                    key=(root,tuple(sorted(changed)),active_word) if factor==0 else (
                        root,radical,tuple(sorted(changed)))
                    add(rows,key,col,orientation)
    return columns,rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('degree',type=int,choices=(13,14))
    parser.add_argument('k',type=int)
    parser.add_argument('label')
    parser.add_argument('--exact',action='store_true')
    args=parser.parse_args()
    types=TARGET_TYPES if args.degree==13 else SOURCE_TYPES
    if args.label not in types or not 0<=args.k<=args.degree:
        raise AssertionError('sector')
    pre=json.loads(PRE.read_text())
    part='theta13_first_lift_target' if args.degree==13 else 'theta14_correction_source'
    expected=pre['radical_graded_counts'][part][args.k][args.label]
    columns,rows=build(args.degree,args.k,types[args.label])
    if args.exact:
        if len(columns)>600:raise AssertionError('exact threshold')
        rank,basis=exact_kernel(rows,len(columns))
        assert len(basis)==expected
        assert all(all(sum(value*vector[col] for col,value in row.items())==0
                       for row in rows.values()) for vector in basis)
        out=BASE/f'theta{args.degree}_first_lift_highest_k{args.k}_{args.label}_v1.json'
        report={'schema':'direct-splitting-fourform330-theta12-first-lift-highest-v1',
                'passed':True,'degree':args.degree,'radical_degree':args.k,
                'type':args.label,'weight_columns':len(columns),'raising_rows':len(rows),
                'rank':rank,'multiplicity':len(basis),
                'basis':[[[list(radical),list(active),coefficient]
                          for (radical,active),coefficient in zip(columns,vector) if coefficient]
                         for vector in basis],
                'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
                'boundary':'Exact abstract highest basis only. Physical target pairing, correction image and first lift remain separate.'}
    else:
        out=BASE/f'theta{args.degree}_first_lift_sparse_k{args.k}_{args.label}_v1.json'
        binary=out.with_suffix('.bin');nnz=sum(map(len,rows.values()))
        with binary.open('wb') as handle:
            handle.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
            for row in rows.values():
                items=sorted(row.items());handle.write(struct.pack('<I',len(items)))
                for col,value in items:handle.write(struct.pack('<Ii',col,value))
        report={'schema':'direct-splitting-fourform330-theta12-first-lift-sparse-v1',
                'passed':True,'degree':args.degree,'radical_degree':args.k,
                'type':args.label,'weight_columns':len(columns),'raising_rows':len(rows),
                'nonzero_entries':nnz,'character_nullity':expected,
                'binary':str(binary.relative_to(ROOT)),'binary_sha256':sha(binary),
                'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
                'boundary':'Exact sparse raising matrix, not a highest basis or a first-lift gate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':len(columns),'rows':len(rows),
                      'nullity':expected,'mode':'exact' if args.exact else 'sparse'}),flush=True)


if __name__=='__main__':main()
