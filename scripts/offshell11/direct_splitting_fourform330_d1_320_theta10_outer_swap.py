#!/usr/bin/env python3
"""Exact factor-swap highest bases for outer theta-ten and target sectors."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta10_lift_preflight.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def raising_residual(seed):
    residual=defaultdict(int);terms=0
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
                    key=(root,tuple(sorted(changed)),active) if factor==0 else (
                        root,radical,tuple(sorted(changed)))
                    residual[key]+=value*orientation;terms+=1
    if any(residual.values()):raise AssertionError('factor-swap highest residual')
    return terms,len(residual)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('kind',choices=('source','target'))
    parser.add_argument('degree',type=int)
    parser.add_argument('label',choices=('36','84','126','16','128'))
    args=parser.parse_args()
    if args.kind=='source':
        n=10
        if not 7<=args.degree<=10 or args.label not in ('36','84','126'):
            raise AssertionError('source arguments')
        previous=n-args.degree
        path=BASE/f'theta10_source_highest_fast_k{previous}_{args.label}.json'
        if not path.exists():path=BASE/f'theta10_source_highest_k{previous}_{args.label}.json'
        out=BASE/f'theta10_source_highest_k{args.degree}_{args.label}.json'
        expected=json.loads(PRE.read_text())['theta10_source_by_radical_degree'][args.degree][args.label]
    else:
        n=9
        if not 6<=args.degree<=9 or args.label not in ('16','128'):
            raise AssertionError('target arguments')
        previous=n-args.degree
        path=BASE/f'theta9_target_highest_j{previous}_{args.label}.json'
        out=BASE/f'theta9_target_highest_j{args.degree}_{args.label}.json'
        expected=None
    prior=json.loads(path.read_text())
    if not prior['passed']:raise AssertionError('prior')
    phase=(-1 if (previous*args.degree)&1 else 1)
    basis=[[[active,radical,phase*value] for radical,active,value in seed]
           for seed in prior['basis']]
    if expected is not None and len(basis)!=expected:
        raise AssertionError(('character',len(basis),expected))
    if len(basis)!=prior['multiplicity']:raise AssertionError('basis count')
    terms=0;keys=0
    for seed in basis:
        count,size=raising_residual(seed);terms+=count;keys+=size
    report={'schema':'direct-splitting-fourform330-theta10-outer-factor-swap-v1',
            'passed':True,'kind':args.kind,'radical_degree':args.degree,
            'source_degree':previous,'external_type':args.label,
            'weight_columns':prior['weight_columns'],
            'raising_rows':prior['raising_rows'],'rank':prior['rank'],
            'multiplicity':len(basis),'basis':basis,
            'factor_swap_sign':phase,'exact_raising_terms_checked':terms,
            'exact_residual_keys_checked':keys,'nonzero_raising_residuals':0,
            'factor_swap_source':str(path.relative_to(ROOT)),
            'factor_swap_sha256':sha(path),
            'boundary':'Exact abstract factor-swap highest basis only. Physical '
                       'Hodge/RJ transport and projected symbol image remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(basis),'raising_terms':terms}),flush=True)


if __name__=='__main__':main()
