#!/usr/bin/env python3
"""Exact Spin9 highest exterior targets for the degree-twelve first lift."""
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

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_lift_preflight.json'
TARGETS={'16':(1,1,1,1),'128':(3,1,1,1)}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(j,target):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),11-j):
        weight=tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns=[]
    for radical in itertools.combinations(range(16),j):
        weight=tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        need=tuple(target[a]-weight[a] for a in range(4))
        columns.extend((radical,indices) for indices in active.get(need,()))
    return columns


def rows_for(j,label):
    columns=columns_at_weight(j,TARGETS[label]);rows=defaultdict(dict)
    for column,(radical,active) in enumerate(columns):
        for root in range(4):
            for factor,items in enumerate((radical,active)):
                for slot,old in enumerate(items):
                    moved=spin.spin_raise(old,root)
                    if moved is None:continue
                    changed=items[:slot]+(moved,)+items[slot+1:]
                    orientation=sign(changed)
                    if not orientation:continue
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (
                        root,radical,tuple(sorted(changed)))
                    add(rows,key,column,orientation)
    return columns,rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(0,1,2,3,4,5,6,7))
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args()
    expected=json.loads(PRE.read_text())['theta11_target_by_radical_degree'][args.j][args.label]
    columns,rows=rows_for(args.j,args.label)
    if args.j<2:
        rank,basis=exact_kernel(rows,len(columns));assert len(basis)==expected
        for vector in basis:
            assert all(sum(value*vector[column] for column,value in row.items())==0
                       for row in rows.values())
        report={'schema':'direct-splitting-fourform330-theta11-target-highest-v1',
                'passed':True,'radical_degree':args.j,'target_type':args.label,
                'weight_columns':len(columns),'raising_rows':len(rows),'rank':rank,
                'multiplicity':len(basis),
                'basis':[[[list(radical),list(active),coefficient]
                          for (radical,active),coefficient in zip(columns,vector) if coefficient]
                         for vector in basis],
                'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
                'boundary':'Abstract exterior highest target only. Physical W320 pairing and correction image remain separate.'}
        out=BASE/f'theta11_target_highest_j{args.j}_{args.label}.json'
    else:
        stem=f'theta11_target_sparse_j{args.j}_{args.label}'
        binary=BASE/f'{stem}.bin';nnz=sum(len(row) for row in rows.values())
        with binary.open('wb') as f:
            f.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
            for row in rows.values():
                items=sorted(row.items());f.write(struct.pack('<I',len(items)))
                for column,value in items:f.write(struct.pack('<Ii',column,value))
        report={'schema':'direct-splitting-fourform330-theta11-target-sparse-v1',
                'passed':True,'j':args.j,'type':args.label,
                'weight_columns':len(columns),'raising_rows':len(rows),
                'nonzero_entries':nnz,'character_nullity':expected,
                'binary':str(binary.relative_to(ROOT)),'binary_sha256':sha(binary),
                'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
                'boundary':'Exact abstract raising matrix only. Modular rank is a lower bound; exact kernel vectors and character must certify highest basis.'}
        out=BASE/f'{stem}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':len(columns),'rows':len(rows),
                      'expected_nullity':expected}),flush=True)


if __name__=='__main__':main()
