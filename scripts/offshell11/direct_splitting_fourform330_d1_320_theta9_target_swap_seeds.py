#!/usr/bin/env python3
"""Check every j5 highest seed after exact j4/j5 factor swapping."""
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
SWAP=BASE/'theta9_target_j4_j5_swap.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def run(label):
    before=BASE/f'theta9_target_highest_j4_{label}.json'
    after=BASE/f'theta9_target_highest_j5_{label}.json'
    a=json.loads(before.read_text());b=json.loads(after.read_text())
    if not (a['passed'] and b['passed'] and b['factor_swap_sha256']==sha(before)):
        raise AssertionError('factor-swap binding')
    if len(a['basis'])!=len(b['basis']):raise AssertionError('basis count')
    checked=0;union=0
    for first,second in zip(a['basis'],b['basis']):
        if second!=[[active,radical,value] for radical,active,value in first]:
            raise AssertionError('swapped seed coefficients')
        residual=defaultdict(int)
        for radical,active,value in second:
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
                        residual[key]+=value*orientation
                        checked+=1
        union+=len(residual)
        if any(residual.values()):raise AssertionError('swapped seed raising residual')
    out=BASE/f'theta9_target_j5_{label}_swap_seed_check.json'
    report={'schema':'direct-splitting-fourform330-theta9-j5-swap-seeds-v1',
            'passed':True,'type':label,'highest_copies':len(b['basis']),
            'raising_terms_checked':checked,'residual_union_keys':union,
            'nonzero_residual_keys':0,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (before,after,SWAP)},
            'boundary':'Complete exact j5 abstract highest seed residuals after signed j4/j5 factor swap. Physical W320 pairing and theta10 image remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'terms':checked,'copies':len(b['basis'])}))


if __name__=='__main__':
    if len(sys.argv)!=2 or sys.argv[1] not in ('16','128'):
        raise SystemExit('usage: script 16|128')
    run(sys.argv[1])
