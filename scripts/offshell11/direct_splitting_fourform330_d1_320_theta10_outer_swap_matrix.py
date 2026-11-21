#!/usr/bin/env python3
"""Full signed raising-matrix permutation for outer factor-swapped sectors."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_d1_320_theta9_target_swap import edges
from direct_splitting_fourform330_d1_320_theta10_source_highest import columns_at_weight as source_columns,TARGETS as SOURCE_TARGETS
from direct_splitting_fourform330_d1_320_theta9_target_highest import columns_at_weight as target_columns,TARGETS as TARGET_TARGETS

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('kind',choices=('source','target'))
    parser.add_argument('degree',type=int)
    parser.add_argument('label',choices=('36','84','126','16','128'))
    args=parser.parse_args()
    n=10 if args.kind=='source' else 9
    low=n-args.degree
    if args.kind=='source':
        if not 7<=args.degree<=10 or args.label not in SOURCE_TARGETS:
            raise AssertionError('source range')
        column_fn=source_columns;weight=SOURCE_TARGETS[args.label]
        output=BASE/f'theta10_source_highest_k{args.degree}_{args.label}.json'
    else:
        if not 6<=args.degree<=9 or args.label not in TARGET_TARGETS:
            raise AssertionError('target range')
        column_fn=target_columns;weight=TARGET_TARGETS[args.label]
        output=BASE/f'theta9_target_highest_j{args.degree}_{args.label}.json'
    if not output.exists():raise AssertionError('seed output absent')
    left=column_fn(low,weight);right=column_fn(args.degree,weight)
    lookup={column:i for i,column in enumerate(right)}
    if len(lookup)!=len(right) or len(left)!=len(right):
        raise AssertionError('column bijection')
    checked=0
    for radical,active in left:
        swapped=(active,radical)
        if swapped not in lookup:raise AssertionError('swapped column absent')
        expected=[((root,a,r),value) for (root,r,a),value in edges(radical,active)]
        if sorted(expected)!=sorted(edges(*swapped)):
            raise AssertionError('signed raising edge mismatch')
        checked+=len(expected)
    report={'schema':'direct-splitting-fourform330-outer-swap-matrix-v1',
            'passed':True,'kind':args.kind,'radical_degree':args.degree,
            'source_degree':low,'external_type':args.label,
            'weight_columns':len(left),'signed_raising_edges_checked':checked,
            'column_permutation_bijective':True,
            'exterior_factor_swap_sign':-1 if (low*args.degree)&1 else 1,
            'seed_receipt':str(output.relative_to(ROOT)),
            'seed_sha256':sha(output),
            'boundary':'Complete abstract signed raising-matrix permutation. '
                       'Physical Hodge/RJ transport and projected symbol image separate.'}
    out=BASE/f'theta10_outer_swap_matrix_{args.kind}_{args.degree}_{args.label}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'columns':len(left),'edges':checked}),flush=True)


if __name__=='__main__':main()
