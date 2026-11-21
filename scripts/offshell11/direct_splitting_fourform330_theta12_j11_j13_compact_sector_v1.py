#!/usr/bin/env python3
"""Exact projected final first-lift images from compact highest bases."""
import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as symbol
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as correction
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(12,13))
    parser.add_argument('mode',choices=('momentum','correction'))
    parser.add_argument('k',type=int,choices=(12,13,14))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    if args.mode=='momentum':assert args.j==12 and args.k==12 and args.branch=='126'
    else:assert args.k in (args.j,args.j+1)
    if args.j==13:assert args.target=='128'
    if args.k==14:assert args.branch!='126'
    label='84' if args.branch.startswith('84') else args.branch
    degree=14 if args.mode=='correction' else 12
    stem=(f'theta14_first_lift_highest_compact_k{args.k}_{label}_v1'
          if degree==14 else
          f'theta12_source_highest_compact_k{args.k}_{label}_v1')
    report_path=BASE/f'{stem}.json';binary=BASE/f'{stem}.bin'
    highest=json.loads(report_path.read_text())
    assert highest['passed'] and highest['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    assert compact['degree']==degree and compact['k']==args.k
    columns=columns_at_weight(degree,args.k,SOURCE_TYPES[label])
    assert len(columns)==compact['width']==highest['weight_columns']
    lookup={key:col for col,key in enumerate(columns)}
    pair=BASE/f'theta13_first_lift_pair_j{args.j}_{args.target}_v1.json'
    operator={'symbol':symbol,'momentum':momentum,'correction':correction}[args.mode]
    Q,terms,target,_=operator.query(args.k,label,args.branch,args.j,args.target,
                                     degree=degree,pair_path_override=pair)
    operators,dependent=extops.basis(label)
    copies=compact['nullity'];target_rows=target['paired_invariant_target_dimension']
    values=[[[Fraction(0),Fraction(0)] for _ in range(target_rows)]
            for _ in range(copies)]
    adjoint_calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            for path,opfactor in operators[ext].items():
                prior_map=operator.adjoint_word(key,path)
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
    out=BASE/f'theta{degree}_{args.mode}_k{args.k}_{args.branch}_j{args.j}_{args.target}_compact_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-final-lift-compact-sector-v1',
            'passed':True,'mode':args.mode,'degree':degree,
            'source_radical_degree':args.k,'branch':args.branch,
            'target_radical_degree':args.j,'target_type':args.target,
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
            'boundary':'One exact final target first-lift momentum or correction block. Full coupled gate and physical controls remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':copies,'target_rows':target_rows,'hits':hits}),flush=True)


if __name__=='__main__':main()
