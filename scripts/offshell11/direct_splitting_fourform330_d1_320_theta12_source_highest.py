#!/usr/bin/env python3
"""Exact Spin9-invariant degree-twelve source kernels for the first lift."""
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
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_lift_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(k,target):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),12-k):
        weight=tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns=[]
    for radical in itertools.combinations(range(16),k):
        weight=tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        need=tuple(target[a]-weight[a] for a in range(4))
        columns.extend((radical,indices) for indices in active.get(need,()))
    return columns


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
                    add(rows,key,column,orientation)
    return columns,rows


def run_small(k,label):
    columns,rows=rows_for(k,label)
    rank,basis=exact_kernel(rows,len(columns))
    expected=json.loads(PRE.read_text())['theta12_source_by_radical_degree'][k][label]
    assert len(basis)==expected,(k,label,len(basis),expected)
    for vector in basis:
        assert all(sum(value*vector[column] for column,value in row.items())==0
                   for row in rows.values())
    report={'schema':'direct-splitting-fourform330-theta12-source-highest-v1',
            'passed':True,'radical_degree':k,'external_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),'rank':rank,
            'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector) if coefficient]
                     for vector in basis],
            'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
            'boundary':'Exact abstract highest source only. Physical transport, correction image and lift remain separate.'}
    out=BASE/f'theta12_source_highest_k{k}_{label}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    return out,report


def export_large(k,label):
    columns,rows=rows_for(k,label)
    expected=json.loads(PRE.read_text())['theta12_source_by_radical_degree'][k][label]
    stem=f'theta12_sparse_kernel_k{k}_{label}'
    path=BASE/f'{stem}.bin'
    nnz=sum(len(row) for row in rows.values())
    with path.open('wb') as out:
        out.write(struct.pack('<8sIIIQ',b'B4KERN01',1,len(columns),len(rows),nnz))
        for row in rows.values():
            items=sorted(row.items())
            out.write(struct.pack('<I',len(items)))
            for column,value in items:out.write(struct.pack('<Ii',column,value))
    report={'schema':'direct-splitting-fourform330-theta12-sparse-kernel-v1',
            'passed':True,'k':k,'type':label,'weight_columns':len(columns),
            'raising_rows':len(rows),'nonzero_entries':nnz,'character_nullity':expected,
            'binary':str(path.relative_to(ROOT)),'binary_sha256':sha(path),
            'bindings':{str(PRE.relative_to(ROOT)):sha(PRE)},
            'boundary':'Exact raising matrix only. Modular rank is only a characteristic-zero lower bound. CRT reconstruction and exact residuals are required for a highest basis.'}
    out=BASE/f'{stem}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    return out,report


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=tuple(range(9)))
    parser.add_argument('label',choices=('36','84','126'))
    args=parser.parse_args()
    if args.k<2:out,report=run_small(args.k,args.label)
    else:out,report=export_large(args.k,args.label)
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':report['weight_columns'],'rows':report['raising_rows'],
                      'character_nullity':report.get('character_nullity',report.get('multiplicity'))}),flush=True)


if __name__=='__main__':main()
