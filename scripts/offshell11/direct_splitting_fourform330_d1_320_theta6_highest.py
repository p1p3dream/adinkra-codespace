#!/usr/bin/env python3
"""Exact Spin9 highest kernels for 105 degree-six scalar source channels."""
import argparse
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel,add
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPECTED={
    0:{'36':1,'84':1,'126':0},
    1:{'36':2,'84':2,'126':3},
    2:{'36':6,'84':7,'126':5},
    3:{'36':6,'84':8,'126':9},
    4:{'36':6,'84':7,'126':5},
    5:{'36':2,'84':2,'126':3},
    6:{'36':1,'84':1,'126':0},
}


def sign(items):
    if len(set(items))!=len(items):return 0
    return -1 if sum(items[i]>items[j] for i in range(len(items))
                     for j in range(i+1,len(items)))&1 else 1


def solve(k,label):
    target=TARGETS[label]
    columns=[(radical,active)
             for radical in itertools.combinations(range(16),k)
             for active in itertools.combinations(range(16),6-k)
             if tuple(sum(spin.sw(i)[a] for i in radical+active)
                      for a in range(4))==target]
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
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (root,radical,tuple(sorted(changed)))
                    add(rows,key,column,orientation)
    rank,basis=exact_kernel(rows,len(columns))
    if len(basis)!=EXPECTED[k][label]:
        raise AssertionError((k,label,len(columns),rank,len(basis)))
    for vector in basis:
        if any(sum(value*vector[column] for column,value in row.items())
               for row in rows.values()):raise AssertionError('highest residual')
    return {'schema':'direct-splitting-fourform330-320-theta6-highest-v1',
            'passed':True,'radical_degree':k,'external_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),
            'rank':rank,'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector)
                      if coefficient] for vector in basis],
            'boundary':'Exact abstract highest kernel only. Physical transport and complete P320 theta6 derivative image are separate.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int)
    parser.add_argument('label',choices=tuple(TARGETS))
    args=parser.parse_args()
    if args.k not in EXPECTED:raise AssertionError('k')
    report=solve(args.k,args.label)
    path=BASE/f'theta6_highest_k{args.k}_{args.label}.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                      'columns':report['weight_columns'],'rank':report['rank'],
                      'multiplicity':report['multiplicity'],
                      'supports':[len(x) for x in report['basis']]}))


if __name__=='__main__':main()
