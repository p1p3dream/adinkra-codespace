#!/usr/bin/env python3
"""Exact theta13 first-lift momentum defect of the 33-term theta12 witness."""
import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as pull

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
WITNESS=BASE/'theta12_j1_scalar_low_symbol_join_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    witness=json.loads(WITNESS.read_text())
    source={tuple(key):Fraction(*pair)
            for key,pair in witness['first_scalar_positive_low_symbol_relation']['support']}
    copies=sorted(copy for k,typ,branch,copy in source
                  if (k,typ,branch)==(args.k,label,args.branch))
    if not copies:raise AssertionError('zero witness sector')
    pair=BASE/f'theta13_first_lift_pair_j{args.k}_{args.target}_v1.json'
    values,counts,highest,_=pull.calculate(args.k,label,args.branch,args.k,args.target,
                                             copies,degree=12,pair_path_override=pair)
    total=[[Fraction(0),Fraction(0)] for _ in values[0]]
    for copy,column in zip(copies,values):
        factor=source[args.k,label,args.branch,copy]
        for i,(re,im) in enumerate(column):
            total[i][0]+=factor*re
            total[i][1]+=factor*im
    out=BASE/f'theta12_witness_momentum_k{args.k}_{args.branch}_j{args.k}_{args.target}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-witness-momentum-sector-v1',
            'passed':True,'radical_degree':args.k,'branch':args.branch,
            'target_type':args.target,'copies':copies,'query_and_adjoint_counts':counts,
            'projected_defect_rational_pairs':[
                [[part.numerator,part.denominator] for part in pair] for pair in total],
            'nonzero_projected_coordinates':sum(any(pair) for pair in total),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (WITNESS,pair,highest)},
            'boundary':'Fixed 33-term source contribution to one complete invariant theta13 target sector. Correction image membership remains separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'nonzero':report['nonzero_projected_coordinates'],
                      'counts':counts}),flush=True)


if __name__=='__main__':main()
