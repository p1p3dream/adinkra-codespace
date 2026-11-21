#!/usr/bin/env python3
"""Exact highest seeds for the bounded theta-eight k=2..5 lift screen."""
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
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
EXPECTED={2:{'36':5,'84':8,'126':11},
          3:{'36':11,'84':15,'126':16},
          4:{'36':11,'84':17,'126':21},
          5:{'36':11,'84':15,'126':16}}


def solve(k,label):
    if k==5:
        # The two 16-spinor factors have identical raising actions. Their
        # interchange conjugates the k=3 matrix to the k=5 matrix exactly.
        earlier=BASE/f'theta8_highest_k3_{label}.json'
        prior=json.loads(earlier.read_text())
        if not prior['passed'] or prior['multiplicity']!=EXPECTED[5][label]:
            raise AssertionError('factor-swap source')
        basis=[[[active,radical,value] for radical,active,value in seed]
               for seed in prior['basis']]
        checks=0
        for seed in basis:
            residual=defaultdict(int)
            for radical,active,value in seed:
                radical=tuple(radical);active=tuple(active)
                for root in range(4):
                    for factor,items in enumerate((radical,active)):
                        for slot,old in enumerate(items):
                            moved=spin.spin_raise(old,root)
                            if moved is None:continue
                            changed=items[:slot]+(moved,)+items[slot+1:]
                            orientation=sign(changed)
                            if not orientation:continue
                            key=(root,tuple(sorted(changed)),active) if factor==0 else (root,radical,tuple(sorted(changed)))
                            residual[key]+=value*orientation
                            checks+=1
            if any(residual.values()):raise AssertionError('factor-swap raising residual')
        return {'schema':'direct-splitting-fourform330-320-theta8-highest-v1',
                'passed':True,'radical_degree':5,'external_type':label,
                'weight_columns':prior['weight_columns'],
                'raising_rows':prior['raising_rows'],'rank':prior['rank'],
                'multiplicity':len(basis),'basis':basis,
                'factor_swap_proof':{'source':str(earlier.relative_to(ROOT)),
                                     'sha256':hashlib.sha256(earlier.read_bytes()).hexdigest(),
                                     'checked_raising_terms':checks,
                                     'identity':'Swap radical and active 16 factors. The total raising operator R⊗1+1⊗R commutes with swap, so source and target matrices differ only by basis permutations and have identical exact rank.'},
                'boundary':'Exact factor-swapped abstract highest kernel. Physical transport and projected theta-seven image are separate.'}
    target=TARGETS[label]
    columns=[(radical,active)
             for radical in itertools.combinations(range(16),k)
             for active in itertools.combinations(range(16),8-k)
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
    return {'schema':'direct-splitting-fourform330-320-theta8-highest-v1',
            'passed':True,'radical_degree':k,'external_type':label,
            'weight_columns':len(columns),'raising_rows':len(rows),
            'rank':rank,'multiplicity':len(basis),
            'basis':[[[list(radical),list(active),coefficient]
                      for (radical,active),coefficient in zip(columns,vector)
                      if coefficient] for vector in basis],
            'boundary':'Exact abstract highest kernel for one bounded k/type block only. Physical transport and projected theta-seven image are separate.'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=tuple(EXPECTED))
    parser.add_argument('label',choices=tuple(TARGETS))
    args=parser.parse_args()
    report=solve(args.k,args.label)
    path=BASE/f'theta8_highest_k{args.k}_{args.label}.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                      'columns':report['weight_columns'],'rank':report['rank'],
                      'multiplicity':report['multiplicity'],
                      'supports':[len(x) for x in report['basis']]}),flush=True)


if __name__=='__main__':main()
