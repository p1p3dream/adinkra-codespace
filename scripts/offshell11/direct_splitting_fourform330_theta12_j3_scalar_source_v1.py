#!/usr/bin/env python3
"""Exact two-coordinate j3 scalar response on theta12 source sectors."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_scalar_all_sector as sector
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
import direct_splitting_fourform330_d1_320_theta10_adjoint_sector as adj
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta12_scalar_target_theta10_j3_basis_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def compact_calculate(k,label,branch,masks):
    report_path=BASE/f'theta12_source_highest_compact_k5_{label}_v1.json'
    binary=BASE/f'theta12_source_highest_compact_k5_{label}_v1.bin'
    report=json.loads(report_path.read_text())
    assert report['passed'] and report['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    columns=columns_at_weight(12,5,SOURCE_TYPES[label])
    assert len(columns)==compact['width']
    lookup={key:i for i,key in enumerate(columns)}
    Q,terms,rows_count=sector.query(3,k,label,branch,degree=12,masks_override=masks)
    operators,dependent=extops.basis(label)
    values=[[[Fraction(0),Fraction(0)] for _ in range(rows_count)]
            for _ in range(compact['nullity'])]
    calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            for path,opfactor in operators[ext].items():
                prior_map=adj.adjoint_word(key,path)
                calls+=1;predecessors+=len(prior_map)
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
    counts={'original_query_terms':terms,
            'distinct_abstract_query_keys':sum(map(len,Q.values())),
            'adjoint_calls':calls,'nonzero_predecessors':predecessors,
            'highest_source_hits':hits,'dependent_external_paths':dependent}
    return values,counts,report_path,binary


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(3,4,5))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    target=json.loads(TARGET.read_text())
    assert target['passed'] and target['invariant_dimension']==2
    masks=target['coordinate_masks']
    if args.k==5:
        values,counts,highest,binary=compact_calculate(args.k,label,args.branch,masks)
        paths=(TARGET,highest,binary)
    else:
        highest=BASE/f'theta12_source_highest_fast_k{args.k}_{label}.json'
        if not highest.exists():highest=BASE/f'theta12_source_highest_k{args.k}_{label}.json'
        source=json.loads(highest.read_text())
        copies=list(range(source['multiplicity']))
        values,counts,_=sector.calculate(3,args.k,label,args.branch,copies,
                                         degree=12,masks_override=masks)
        paths=(TARGET,highest)
    assert all(len(value)==2 for value in values)
    out=BASE/f'theta12_j3_scalar_source_k{args.k}_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j3-scalar-source-v1',
            'passed':True,'target_radical_degree':3,'source_radical_degree':args.k,
            'branch':args.branch,'copies':list(range(len(values))),
            'target_coordinate_masks':masks,
            'query_and_adjoint_counts':counts,
            'scalar_pivot_values_rational_pairs':[
                [[[part.numerator,part.denominator] for part in pair]
                 for pair in column] for column in values],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'Exact two detecting scalar coordinates for one theta12 source sector. Zero-symbol and first-lift compatibility remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(values),'nonzero':sum(any(any(pair) for pair in column)
                                                         for column in values),
                      'hits':counts['highest_source_hits']}),flush=True)


if __name__=='__main__':main()
