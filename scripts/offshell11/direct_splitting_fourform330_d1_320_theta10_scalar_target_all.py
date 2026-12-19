#!/usr/bin/env python3
"""Exact abstract Spin9 scalar targets in degree eight by radical grade."""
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
from p06_selector_n1_128_right128_total768_highest import add
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta10_leading_scalar_target_character.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(j):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),8-j):
        weight=tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns=[]
    for radical in itertools.combinations(range(16),j):
        weight=tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        columns.extend((radical,indices) for indices in active.get(tuple(-x for x in weight),()))
    return columns


def rows_for(j):
    columns=columns_at_weight(j);rows=defaultdict(dict)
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
    parser.add_argument('j',type=int,choices=(0,1,2,3,4))
    args=parser.parse_args()
    expected=json.loads(CHAR.read_text())['by_radical_degree'][args.j]['scalar_multiplicity']
    columns,rows=rows_for(args.j)
    stem=f'theta10_scalar_target_sparse_j{args.j}'
    binary=BASE/f'{stem}.bin';nnz=sum(len(row) for row in rows.values())
    with binary.open('wb') as out:
        out.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
        for row in rows.values():
            items=sorted(row.items());out.write(struct.pack('<I',len(items)))
            for column,value in items:out.write(struct.pack('<Ii',column,value))
    report={'schema':'direct-splitting-fourform330-theta10-scalar-target-sparse-v1',
            'passed':True,'radical_degree':args.j,'weight_columns':len(columns),
            'raising_rows':len(rows),'nonzero_entries':nnz,
            'character_nullity':expected,'binary':str(binary.relative_to(ROOT)),
            'binary_sha256':sha(binary),'bindings':{str(CHAR.relative_to(ROOT)):sha(CHAR)},
            'boundary':'Abstract scalar-target raising matrix only. Modular rank and exact kernels, physical transport and scalar map remain separate.'}
    out=BASE/f'{stem}.json';out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':len(columns),'rows':len(rows),'expected':expected}),flush=True)


if __name__=='__main__':main()
