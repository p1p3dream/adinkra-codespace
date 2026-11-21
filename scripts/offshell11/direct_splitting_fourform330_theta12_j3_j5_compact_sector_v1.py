#!/usr/bin/env python3
"""Exact j5 first-lift images from compact theta12 and theta14 highest bases."""
import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as correction
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=('momentum','correction'))
    parser.add_argument('k',type=int,choices=(5,6))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    if args.mode=='momentum' and args.k!=5:raise AssertionError('momentum preserves radical grade')
    label='84' if args.branch.startswith('84') else args.branch
    degree=12 if args.mode=='momentum' else 14
    if degree==12:
        report_path=BASE/f'theta12_source_highest_compact_k5_{label}_v1.json'
        binary=BASE/f'theta12_source_highest_compact_k5_{label}_v1.bin'
    else:
        report_path=BASE/f'theta14_first_lift_highest_compact_k{args.k}_{label}_v1.json'
        binary=BASE/f'theta14_first_lift_highest_compact_k{args.k}_{label}_v1.bin'
    pair=BASE/f'theta13_first_lift_pair_j5_{args.target}_v1.json'
    highest=json.loads(report_path.read_text())
    assert highest['passed'] and highest['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    assert compact['degree']==degree and compact['k']==args.k
    columns=columns_at_weight(degree,args.k,SOURCE_TYPES[label])
    assert len(columns)==compact['width']==highest['weight_columns']
    lookup={key:col for col,key in enumerate(columns)}
    if args.mode=='momentum':
        Q,terms,target,_=momentum.query(args.k,label,args.branch,5,args.target,
                                         degree=degree,pair_path_override=pair)
        adjoint=momentum.adjoint_word
    else:
        Q,terms,target,_=correction.query(args.k,label,args.branch,5,args.target,
                                           degree=degree,pair_path_override=pair)
        adjoint=correction.adjoint_word
    operators,dependent=extops.basis(label)
    copies=compact['nullity'];target_rows=target['paired_invariant_target_dimension']
    values=[[[Fraction(0),Fraction(0)] for _ in range(target_rows)]
            for _ in range(copies)]
    adjoint_calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            for path,opfactor in operators[ext].items():
                prior_map=adjoint(key,path)
                adjoint_calls+=1;predecessors+=len(prior_map)
                for prior,orientation in prior_map.items():
                    col=lookup.get(prior)
                    if col is None:continue
                    factor=opfactor*orientation
                    for copy,vector in enumerate(compact['vectors']):
                        coefficient=vector[col]
                        if not coefficient:continue
                        scale=factor*coefficient
                        for rowid,(re,im) in rows.items():
                            values[copy][rowid][0]+=scale*re
                            values[copy][rowid][1]+=scale*im
                            hits+=1
    out=BASE/f'theta{degree}_{args.mode}_k{args.k}_{args.branch}_j5_{args.target}_compact_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-compact-sector-v1',
            'passed':True,'mode':args.mode,'degree':degree,'source_radical_degree':args.k,
            'branch':args.branch,'target_radical_degree':5,'target_type':args.target,
            'copies':list(range(copies)),'target_rows':target_rows,
            'query_and_adjoint_counts':{'original_query_terms':terms,
                                        'distinct_abstract_query_keys':sum(map(len,Q.values())),
                                        'adjoint_calls':adjoint_calls,
                                        'nonzero_predecessors':predecessors,
                                        'highest_source_hits':hits,
                                        'dependent_external_paths':dependent},
            'projected_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (report_path,binary,pair)},
            'boundary':'One exact target-grade-five momentum or correction block. The complete coupled first-lift gate remains separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':copies,'target_rows':target_rows,'hits':hits}),flush=True)


if __name__=='__main__':main()
