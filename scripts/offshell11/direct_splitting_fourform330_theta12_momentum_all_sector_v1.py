#!/usr/bin/env python3
"""Whole theta12 source momentum block on a theta13 invariant target sector."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as pull

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3,4))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    pre=json.loads(PRE.read_text())
    count=pre['radical_graded_counts']['theta12_leading_source'][args.k][label]
    pair=BASE/f'theta13_first_lift_pair_j{args.k}_{args.target}_v1.json'
    copies=list(range(count))
    values,counts,highest,_=pull.calculate(args.k,label,args.branch,args.k,args.target,
                                             copies,degree=12,pair_path_override=pair)
    out=BASE/f'theta12_momentum_all_k{args.k}_{args.branch}_j{args.k}_{args.target}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-momentum-all-sector-v1',
            'passed':True,'source_radical_degree':args.k,'branch':args.branch,
            'target_type':args.target,'copies':copies,'query_and_adjoint_counts':counts,
            'projected_momentum_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (PRE,pair,highest)},
            'boundary':'Complete source momentum block for one j=k target sector. Coupled zero-symbol and correction equations remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'rows':counts['target_rows'],
                      'hits':counts['highest_source_hits']}),flush=True)


if __name__=='__main__':main()
