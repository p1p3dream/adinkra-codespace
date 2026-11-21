#!/usr/bin/env python3
"""Exact abstract highest sources for the bounded theta-ten first-lift map."""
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
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta10_lift_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(k,target):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),10-k):
        weight=tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns=[]
    for radical in itertools.combinations(range(16),k):
        weight=tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        need=tuple(target[a]-weight[a] for a in range(4))
        columns.extend((radical,indices) for indices in active.get(need,()))
    return columns


def solve(k,label):
    pre=json.loads(PRE.read_text())
    expected=pre['theta10_source_by_radical_degree'][k][label]
    if k==6:
        source=BASE/f'theta10_source_highest_k4_{label}.json'
        if not source.exists():
            source=BASE/f'theta10_source_highest_fast_k4_{label}.json'
        prior=json.loads(source.read_text())
        if not prior['passed'] or prior['multiplicity']!=expected:
            raise AssertionError('factor swap')
        basis=[[[active,radical,value] for radical,active,value in seed]
               for seed in prior['basis']]
        return {'schema':'direct-splitting-fourform330-theta10-source-highest-v1',
                'passed':True,'radical_degree':k,'external_type':label,
                'weight_columns':prior['weight_columns'],
                'raising_rows':prior['raising_rows'],'rank':prior['rank'],
                'multiplicity':len(basis),'basis':basis,
                'factor_swap_source':str(source.relative_to(ROOT)),
                'factor_swap_sha256':sha(source),
                'boundary':'Exact factor-swapped abstract highest basis only. Signed matrix permutation is separately bound; physical transport and first-lift image remain open.'}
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
    rank,basis=exact_kernel(rows,len(columns))
    if len(basis)!=expected:
        raise AssertionError(('source multiplicity',k,label,len(columns),rank,len(basis),expected))
    for vector in basis:
        if any(sum(value*vector[column] for column,value in row.items())
               for row in rows.values()):
            raise AssertionError('highest residual')
    return {'schema':'direct-splitting-fourform330-theta10-source-highest-v1',
            'passed':True,'radical_degree':k,'external_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),'rank':rank,
            'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector)
                      if coefficient] for vector in basis],
            'boundary':'Exact abstract highest kernel for one theta-ten source block. External coevaluation, physical transport and first-lift image remain separate.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=tuple(range(7)))
    parser.add_argument('label',choices=tuple(TARGETS))
    args=parser.parse_args()
    report=solve(args.k,args.label)
    out=BASE/f'theta10_source_highest_k{args.k}_{args.label}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'weight_columns':report['weight_columns'],
                      'raising_rows':report['raising_rows'],
                      'multiplicity':report['multiplicity'],
                      'basis_supports':[len(seed) for seed in report['basis']]}),flush=True)


if __name__=='__main__':main()
