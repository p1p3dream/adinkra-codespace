#!/usr/bin/env python3
"""Exact abstract highest bases for necessary theta-nine W320 target blocks."""
import argparse
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PREFLIGHT = BASE / 'theta10_lift_preflight.json'
TARGETS = {'16':(1,1,1,1),'128':(3,1,1,1)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def columns_at_weight(j,target):
    active = defaultdict(list)
    for indices in itertools.combinations(range(16),9-j):
        weight = tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    columns = []
    for radical in itertools.combinations(range(16),j):
        radical_weight = tuple(sum(spin.sw(i)[a] for i in radical) for a in range(4))
        complement = tuple(target[a]-radical_weight[a] for a in range(4))
        columns.extend((radical,indices) for indices in active.get(complement,()))
    return columns


def solve(j,label):
    pre = json.loads(PREFLIGHT.read_text())
    expected = pre['theta9_target_by_radical_degree'][j][label]
    if j==5:
        source = BASE / f'theta9_target_highest_j4_{label}.json'
        prior = json.loads(source.read_text())
        if not prior['passed'] or prior['multiplicity']!=expected:
            raise AssertionError('factor swap')
        basis = [[[active,radical,value] for radical,active,value in seed]
                 for seed in prior['basis']]
        return {'schema':'direct-splitting-fourform330-320-theta9-target-highest-v1',
                'passed':True,'radical_degree':j,'target_type':label,
                'weight_columns':prior['weight_columns'],
                'raising_rows':prior['raising_rows'],'rank':prior['rank'],
                'multiplicity':len(basis),'basis':basis,
                'factor_swap_source':str(source.relative_to(ROOT)),
                'factor_swap_sha256':sha(source),
                'boundary':'Exact factor-swapped abstract highest basis only. Physical W320 embedding and invariant target pairing remain open.'}
    target=TARGETS[label]
    columns=columns_at_weight(j,target)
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
        raise AssertionError(('target multiplicity',j,label,len(columns),rank,len(basis),expected))
    for vector in basis:
        if any(sum(value*vector[column] for column,value in row.items())
               for row in rows.values()):
            raise AssertionError('highest residual')
    return {'schema':'direct-splitting-fourform330-320-theta9-target-highest-v1',
            'passed':True,'radical_degree':j,'target_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),'rank':rank,
            'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector)
                      if coefficient] for vector in basis],
            'boundary':'Exact abstract highest basis only. Physical W320 embedding, nondegenerate target pairing and first-lift map remain open.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=tuple(range(6)))
    parser.add_argument('label',choices=tuple(TARGETS))
    args=parser.parse_args()
    data=solve(args.j,args.label)
    out=BASE/f'theta9_target_highest_j{args.j}_{args.label}.json'
    out.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'weight_columns':data['weight_columns'],
                      'raising_rows':data['raising_rows'],
                      'multiplicity':data['multiplicity'],
                      'basis_supports':[len(seed) for seed in data['basis']]}),flush=True)


if __name__=='__main__':
    main()
