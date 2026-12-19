#!/usr/bin/env python3
"""Pull the second-order obstruction dual across every grade-six first correction."""
import argparse
import hashlib
import json
import math
import struct
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_momentum_pullback as momentum
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
DUAL=BASE/'theta12_j8_second_j6_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    args=parser.parse_args();label='84' if args.branch.startswith('84') else args.branch
    exact=json.loads(DUAL.read_text());assert exact['passed']
    dual=exact['certificate']['dual_support'];denominator=math.lcm(*(d for _,_,d in dual))
    weighted={row:n*(denominator//d) for row,n,d in dual}
    assert all(i%2==0 for i in weighted)
    basis_path=BASE/f'theta14_first_lift_highest_compact_k6_{label}_v1.json'
    binary=basis_path.with_suffix('.bin')
    basis=json.loads(basis_path.read_text());assert basis['passed']
    assert basis['basis_binary_sha256']==sha(binary)
    with binary.open('rb') as f:
        magic,version,degree,k,width,nullity=struct.unpack('<8sIIIII',f.read(28))
    assert (magic,version,degree,k,width,nullity)==(
        b'B4BAS001',1,14,6,basis['weight_columns'],basis['multiplicity'])
    vectors=np.memmap(binary,dtype='<i4',mode='r',offset=28,shape=(nullity,width))
    columns=columns_at_weight(14,6,SOURCE_TYPES[label])
    assert len(columns)==width
    lookup={key:i for i,key in enumerate(columns)}
    operators,dependent=extops.basis(label)
    scale=math.lcm(*(v.denominator for operator in operators for v in operator.values()))
    values=[0]*nullity
    paths=[DUAL,basis_path,binary]
    counts=[]
    for target,start in (('16',0),('128',272)):
        pair=BASE/f'theta15_second_lift_pair_j6_{target}_v1.json';paths.append(pair)
        Q,terms,_,_=momentum.query(6,label,args.branch,6,target,
                                   degree=14,pair_path_override=pair)
        calls=predecessors=hits=nonzero_dual_keys=0
        for ext,by_key in Q.items():
            for key,readings in by_key.items():
                qdual=sum(weighted.get(start+2*rowid,0)*re
                          +weighted.get(start+2*rowid+1,0)*im
                          for rowid,(re,im) in readings.items())
                if not qdual:continue
                nonzero_dual_keys+=1
                for path,factor in operators[ext].items():
                    scaled=int(factor*scale)
                    prior_map=momentum.adjoint_word(key,path)
                    calls+=1;predecessors+=len(prior_map)
                    for prior,orientation in prior_map.items():
                        col=lookup.get(prior)
                        if col is None:continue
                        common=qdual*orientation*scaled
                        for copy,coefficient in enumerate(vectors[:,col]):
                            if coefficient:
                                values[copy]+=common*int(coefficient)
                                hits+=1
        counts.append({'target_type':target,'original_query_terms':terms,
                       'distinct_abstract_query_keys':sum(map(len,Q.values())),
                       'nonzero_dual_query_keys':nonzero_dual_keys,
                       'adjoint_calls':calls,'nonzero_predecessors':predecessors,
                       'highest_source_hits':hits})
        print('target',target,'calls',calls,'hits',hits,flush=True)
    rational=[[Fraction(x,denominator*scale).numerator,
               Fraction(x,denominator*scale).denominator] for x in values]
    out=BASE/f'theta12_j8_second_j6_dual_pullback_k6_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-j6-dual-pullback-v1',
            'passed':True,'source_radical_degree':6,'physical_branch':args.branch,
            'copies':nullity,'dual_pulled_source_values':rational,
            'nonzero_copies':sum(bool(n) for n,d in rational),
            'query_and_adjoint_counts':counts,'dependent_external_paths':dependent,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (*paths,Path(__file__))},
            'boundary':'Exact second-order coker-dual pullback on one complete grade-six first-correction branch. Whole first-lift kernel rank and scalar coexistence remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'branch':args.branch,'copies':nullity,
                      'nonzero_copies':report['nonzero_copies']}),flush=True)


if __name__=='__main__':main()
