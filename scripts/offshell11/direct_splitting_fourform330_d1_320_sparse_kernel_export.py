#!/usr/bin/env python3
"""Export exact Spin9 raising matrices for independent modular kernel preflight."""
import argparse
import hashlib
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_higher_character import TARGETS
from direct_splitting_fourform330_d1_320_theta10_source_highest import columns_at_weight

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
MAGIC=b'B4KERN01'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rows_for(k,label):
    columns=columns_at_weight(k,TARGETS[label])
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
                    row=rows[key]
                    value=row.get(column,0)+orientation
                    if value:row[column]=value
                    else:row.pop(column,None)
    return columns,rows


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4,5))
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args()
    columns,rows=rows_for(args.k,args.label)
    stem=f'theta10_sparse_kernel_k{args.k}_{args.label}'
    path=BASE/f'{stem}.bin'
    nnz=sum(len(row) for row in rows.values())
    with path.open('wb') as out:
        out.write(struct.pack('<8sIIIQ',MAGIC,1,len(columns),len(rows),nnz))
        for row in rows.values():
            items=sorted(row.items())
            out.write(struct.pack('<I',len(items)))
            for column,value in items:
                out.write(struct.pack('<Ii',column,value))
    report={'schema':'direct-splitting-fourform330-theta10-sparse-kernel-export-v1',
            'passed':True,'k':args.k,'type':args.label,
            'weight_columns':len(columns),'raising_rows':len(rows),'nonzero_entries':nnz,
            'binary':str(path.relative_to(ROOT)),'binary_sha256':sha(path),
            'boundary':'Exact raising-matrix export only. Modular rank is a lower bound '
                       'for characteristic-zero rank; a kernel basis requires exact '
                       'integer/rational reconstruction and residual verification.'}
    receipt=BASE/f'{stem}.json'
    receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(receipt.relative_to(ROOT)),'sha256':sha(receipt),
                      'width':len(columns),'rows':len(rows),'nnz':nnz,
                      'binary_bytes':path.stat().st_size}),flush=True)


if __name__=='__main__':main()
