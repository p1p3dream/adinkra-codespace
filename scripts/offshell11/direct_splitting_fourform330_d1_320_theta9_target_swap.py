#!/usr/bin/env python3
"""Exact signed raising-matrix permutation for theta-nine j4/j5 factors."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_theta9_target_highest import columns_at_weight,TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SIZE=BASE/'theta10_highest_size_preflight.json'
OUT=BASE/'theta9_target_j4_j5_swap.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def edges(radical,active):
    out=[]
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
                out.append((key,orientation))
    return out


def main():
    size=json.loads(SIZE.read_text())
    if not size['passed']:raise AssertionError('size gate')
    blocks={}
    for label,target in TARGETS.items():
        left=columns_at_weight(4,target)
        right=columns_at_weight(5,target)
        right_lookup={column:i for i,column in enumerate(right)}
        if len(left)!=len(right):raise AssertionError('column counts')
        permutation=[];checked=0
        for radical,active in left:
            swapped=(active,radical)
            if swapped not in right_lookup:raise AssertionError('swap missing')
            permutation.append(right_lookup[swapped])
            expected=[((root,act,rad),coefficient)
                      for (root,rad,act),coefficient in edges(radical,active)]
            actual=edges(*swapped)
            if sorted(expected)!=sorted(actual):
                raise AssertionError(('raising row sign',label,radical,active))
            checked+=len(expected)
        if len(set(permutation))!=len(right):raise AssertionError('nonbijective columns')
        blocks[label]={'weight_columns':len(left),
                       'signed_raising_edges_checked':checked,
                       'column_permutation_bijective':True,
                       'exterior_factor_swap_sign':1}
    report={'schema':'direct-splitting-fourform330-theta9-target-j4-j5-swap-v1',
            'passed':True,'blocks':blocks,
            'identity':'The two 16-spinor factors have identical raising actions. Swapping radical degree4 and active degree5 gives a column bijection and signed row bijection. The full exterior reordering sign (-1)^(4*5)=+1.',
            'bindings':{str(SIZE.relative_to(ROOT)):sha(SIZE)},
            'boundary':'Exact abstract raising-matrix permutation only. Highest seed residual checks follow after j4 bases are exported; physical W320 target pairing remains separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'edges':{x:y['signed_raising_edges_checked'] for x,y in blocks.items()}}))


if __name__=='__main__':main()
