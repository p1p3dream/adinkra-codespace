#!/usr/bin/env python3
"""Exact sparse raising matrix for the theta10 j2 scalar target."""
import hashlib
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_first_lift_highest_export_v1 import build

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CHAR=BASE/'theta12_character_preflight_v1.json'
OUT=BASE/'theta12_scalar_target_theta10_j2_sparse_v1.json'
MATRIX=BASE/'theta12_scalar_target_theta10_j2_sparse_v1.bin'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    char=json.loads(CHAR.read_text())
    assert char['passed'] and char['radical_graded_counts']['theta10_scalar_target'][2]['singlets']==1
    columns,rows=build(10,2,(0,0,0,0))
    nnz=sum(map(len,rows.values()))
    with MATRIX.open('wb') as handle:
        handle.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
        for row in rows.values():
            items=sorted(row.items());handle.write(struct.pack('<I',len(items)))
            for col,value in items:handle.write(struct.pack('<Ii',col,value))
    receipt={'schema':'direct-splitting-fourform330-theta12-scalar-target-theta10-j2-sparse-v1',
             'passed':True,'radical_degree':2,'theta_degree':10,
             'weight_columns':len(columns),'raising_rows':len(rows),
             'nonzero_entries':nnz,'character_nullity':1,
             'binary':str(MATRIX.relative_to(ROOT)),'binary_sha256':sha(MATRIX),
             'bindings':{str(CHAR.relative_to(ROOT)):sha(CHAR)},
             'boundary':'Exact raising matrix only. Modular rank, exact basis, physical scalar pivot and source response remain separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'columns':len(columns),'rows':len(rows),'nnz':nnz}))


if __name__=='__main__':main()
