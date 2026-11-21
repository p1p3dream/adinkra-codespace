#!/usr/bin/env python3
"""Exact signed k4/k6 factor swap in the theta-ten correction source."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign
from direct_splitting_fourform330_d1_320_higher_character import TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SIZE=BASE/'theta10_highest_size_preflight.json'
OUT=BASE/'theta10_source_k4_k6_swap.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def columns(k,target):
    active=defaultdict(list)
    for indices in itertools.combinations(range(16),10-k):
        weight=tuple(sum(spin.sw(i)[a] for i in indices) for a in range(4))
        active[weight].append(indices)
    result=[]
    for radial in itertools.combinations(range(16),k):
        weight=tuple(sum(spin.sw(i)[a] for i in radial) for a in range(4))
        need=tuple(target[a]-weight[a] for a in range(4))
        result.extend((radial,indices) for indices in active.get(need,()))
    return result


def edges(radial,active):
    output=[]
    for root in range(4):
        for factor,items in enumerate((radial,active)):
            for slot,old in enumerate(items):
                moved=spin.spin_raise(old,root)
                if moved is None:continue
                changed=items[:slot]+(moved,)+items[slot+1:]
                orientation=sign(changed)
                if not orientation:continue
                key=(root,tuple(sorted(changed)),active) if factor==0 else (
                    root,radial,tuple(sorted(changed)))
                output.append((key,orientation))
    return output


def main():
    size=json.loads(SIZE.read_text())
    if not size['passed']:raise AssertionError('size gate')
    blocks={}
    for label,target in TARGETS.items():
        left=columns(4,target);right=columns(6,target)
        lookup={key:index for index,key in enumerate(right)}
        if len(left)!=len(right):raise AssertionError('column counts')
        checked=0;permutation=[]
        for radical,active in left:
            swapped=(active,radical)
            if swapped not in lookup:raise AssertionError('missing swapped column')
            permutation.append(lookup[swapped])
            expected=[((root,act,rad),coefficient)
                      for (root,rad,act),coefficient in edges(radical,active)]
            if sorted(expected)!=sorted(edges(*swapped)):
                raise AssertionError(('raising sign',label,radical,active))
            checked+=len(expected)
        if len(set(permutation))!=len(right):raise AssertionError('column bijection')
        blocks[label]={'weight_columns':len(left),
                       'signed_raising_edges_checked':checked,
                       'column_permutation_bijective':True,
                       'exterior_factor_swap_sign':1}
    report={'schema':'direct-splitting-fourform330-theta10-source-k4-k6-swap-v1',
            'passed':True,'blocks':blocks,
            'identity':'The two 16-spinor factors carry the same raising action. Interchanging radical degree4 and active degree6 gives a signed row/column permutation; full exterior sign (-1)^(4*6)=+1.',
            'bindings':{str(SIZE.relative_to(ROOT)):sha(SIZE)},
            'boundary':'Abstract raising-matrix permutation only. Exact k4 highest kernels, k6 swapped seed residuals, physical transport and theta10 image remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'edges':{x:y['signed_raising_edges_checked'] for x,y in blocks.items()}}))


if __name__=='__main__':main()
