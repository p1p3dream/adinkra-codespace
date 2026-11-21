#!/usr/bin/env python3
"""Exact scalar response of high-grade theta12 strict-parent source sectors."""
import argparse
import hashlib
import json
import sys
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


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(8,9))
    parser.add_argument('k',type=int)
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    args=parser.parse_args()
    assert args.j<=args.k<=args.j+2
    label='84' if args.branch.startswith('84') else args.branch
    target_path=BASE/f'theta12_scalar_target_theta10_j{args.j}_swap_v1.json'
    target=json.loads(target_path.read_text())
    assert target['passed'] and target['invariant_dimension']==1
    mask=target['coordinate_mask']
    highest=BASE/f'theta12_source_highest_compact_k{args.k}_{label}_v1.json'
    binary=highest.with_suffix('.bin')
    source=json.loads(highest.read_text())
    assert source['passed'] and source['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    columns=columns_at_weight(12,args.k,SOURCE_TYPES[label])
    assert len(columns)==compact['width']
    lookup={key:i for i,key in enumerate(columns)}
    Q,terms,count=sector.query(args.j,args.k,label,args.branch,degree=12,
                               masks_override=[mask])
    assert count==1
    operators,dependent=extops.basis(label)
    values=[[Fraction(0),Fraction(0)] for _ in range(compact['nullity'])]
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
                            assert rowid==0
                            values[copy][0]+=scale*re
                            values[copy][1]+=scale*im
                            hits+=1
    counts={'original_query_terms':terms,
            'distinct_abstract_query_keys':sum(map(len,Q.values())),
            'adjoint_calls':calls,'nonzero_predecessors':predecessors,
            'highest_source_hits':hits,'dependent_external_paths':dependent}
    out=BASE/f'theta12_j{args.j}_scalar_source_k{args.k}_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-high-scalar-source-v1',
            'passed':True,'target_radical_degree':args.j,
            'source_radical_degree':args.k,'branch':args.branch,
            'copies':list(range(len(values))),
            'target_coordinate_mask':mask,'query_and_adjoint_counts':counts,
            'scalar_pivot_values_rational_pairs':[
                [[part.numerator,part.denominator] for part in pair]
                for pair in values],
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (target_path,highest,binary,Path(__file__))},
            'boundary':'Exact detecting scalar coordinate for one theta12 source sector. Zero-symbol and first-lift compatibility remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(values),
                      'nonzero':sum(bool(re or im) for re,im in values),
                      'hits':hits}),flush=True)


if __name__=='__main__':main()
