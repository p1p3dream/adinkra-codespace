#!/usr/bin/env python3
"""Exact abstract 16/128 highest bases for the complete theta-seven target."""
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
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGETS={'16':(1,1,1,1),'128':(3,1,1,1)}
EXPECTED={0:{'16':1,'128':1},1:{'16':2,'128':5},
          2:{'16':4,'128':12},3:{'16':8,'128':17},
          4:{'16':8,'128':17},5:{'16':4,'128':12},
          6:{'16':2,'128':5},7:{'16':1,'128':1}}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def solve(j,label):
    target=TARGETS[label]
    if j>3:
        source=BASE/f'theta7_target_highest_j{7-j}_{label}.json'
        prior=json.loads(source.read_text())
        if not prior['passed'] or prior['multiplicity']!=EXPECTED[j][label]:
            raise AssertionError('swap source')
        basis=[[[active,radical,value] for radical,active,value in seed]
               for seed in prior['basis']]
        return {'schema':'direct-splitting-fourform330-320-theta7-target-highest-v1',
                'passed':True,'radical_degree':j,'target_type':label,
                'weight_columns':prior['weight_columns'],
                'raising_rows':prior['raising_rows'],'rank':prior['rank'],
                'multiplicity':len(basis),'basis':basis,
                'factor_swap_source':str(source.relative_to(ROOT)),
                'factor_swap_sha256':sha(source),
                'boundary':'Exact abstract factor swap only. W320 physical '
                           'embedding and target-dual pairings remain open.'}
    columns=[(radical,active)
             for radical in itertools.combinations(range(16),j)
             for active in itertools.combinations(range(16),7-j)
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
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (
                        root,radical,tuple(sorted(changed)))
                    add(rows,key,column,orientation)
    rank,basis=exact_kernel(rows,len(columns))
    if len(basis)!=EXPECTED[j][label]:
        raise AssertionError(('target multiplicity',j,label,len(basis)))
    for vector in basis:
        if any(sum(value*vector[column] for column,value in row.items())
               for row in rows.values()):
            raise AssertionError('highest residual')
    return {'schema':'direct-splitting-fourform330-320-theta7-target-highest-v1',
            'passed':True,'radical_degree':j,'target_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),
            'rank':rank,'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector)
                      if coefficient] for vector in basis],
            'boundary':'Exact abstract Spin9 16/128 highest kernel in the '
                       'two exterior spinor factors. Physical W320 embedding, '
                       'target-dual pairing and P320 source map remain open.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=tuple(range(8)))
    parser.add_argument('label',choices=tuple(TARGETS))
    args=parser.parse_args()
    report=solve(args.j,args.label)
    out=BASE/f'theta7_target_highest_j{args.j}_{args.label}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':report['weight_columns'],'rank':report['rank'],
                      'multiplicity':report['multiplicity'],
                      'supports':[len(x) for x in report['basis']]}),flush=True)


if __name__=='__main__':main()
