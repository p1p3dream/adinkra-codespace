#!/usr/bin/env python3
"""Exact sparse raising matrix for the theta10 j1 scalar target of theta12 L330."""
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
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_scalar_target_theta10_j1_sparse_v1.json'
MATRIX=BASE/'theta12_scalar_target_theta10_j1_sparse_v1.bin'
CHAR=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight():
    active=defaultdict(list)
    for word in itertools.combinations(range(16),9):
        weight=tuple(sum(spin.sw(i)[a] for i in word) for a in range(4))
        active[weight].append(word)
    columns=[]
    for radical in range(16):
        need=tuple(-x for x in spin.sw(radical))
        columns.extend(((radical,),word) for word in active.get(need,()))
    return columns


def rows_for(columns):
    rows=defaultdict(dict)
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
                    rows[key][column]=orientation
    return rows


def main():
    char=json.loads(CHAR.read_text())
    if char['radical_graded_counts']['theta10_scalar_target'][1]['total']!=1:
        raise AssertionError('scalar character')
    columns=columns_at_weight();rows=rows_for(columns)
    if len(columns)!=2208 or len(rows)!=5132:
        raise AssertionError(('matrix dimensions',len(columns),len(rows)))
    nnz=sum(len(row) for row in rows.values())
    with MATRIX.open('wb') as out:
        out.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
        for row in rows.values():
            items=sorted(row.items())
            out.write(struct.pack('<I',len(items)))
            for column,value in items:
                out.write(struct.pack('<Ii',column,value))
    receipt={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j1-sparse-v1',
             'passed':True,'radical_degree':1,'theta_degree':10,
             'weight_columns':len(columns),'raising_rows':len(rows),
             'nonzero_entries':nnz,'character_nullity':1,
             'binary':str(MATRIX.relative_to(ROOT)),'binary_sha256':sha(MATRIX),
             'bindings':{str(CHAR.relative_to(ROOT)):sha(CHAR)},
             'boundary':'Exact raising matrix and character only. Modular and exact kernel, physical pivot and L330 scalar response remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'width':len(columns),'rows':len(rows),'nnz':nnz,
                      'binary_bytes':MATRIX.stat().st_size}))


if __name__=='__main__':main()
