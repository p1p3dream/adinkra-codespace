#!/usr/bin/env python3
"""Exact grade-six second-order defect of the first-lift scalar witness."""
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
WITNESS=BASE/'theta12_j8_final_lift_exact_witness_v1.json'
BRIDGE=BASE/'theta15_theta16_j6_active_hodge_bridge_v1.json'
BASIS=BASE/'theta14_first_lift_highest_compact_k6_84_v1.json'
BINARY=BASIS.with_suffix('.bin')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def weighted_seed():
    witness=json.loads(WITNESS.read_text());basis=json.loads(BASIS.read_text())
    assert witness['passed'] and basis['passed'] and basis['multiplicity']==69
    terms=[(i-1074,n,d) for i,n,d in witness['witness_support'] if 1074<=i<1143]
    assert len(terms)==69 and [i for i,_,_ in terms]==list(range(69))
    denominator=math.lcm(*(d for _,_,d in terms))
    coefficients=np.asarray([n*(denominator//d) for _,n,d in terms],dtype=np.int64)
    bound=int(np.abs(coefficients).sum())*basis['max_integer_coefficient']
    assert bound<1<<63
    with BINARY.open('rb') as f:
        magic,version,degree,k,width,nullity=struct.unpack('<8sIIIII',f.read(28))
    assert (magic,version,degree,k,width,nullity)==(b'B4BAS001',1,14,6,280014,69)
    assert basis['basis_binary_sha256']==sha(BINARY)
    vectors=np.memmap(BINARY,dtype='<i4',mode='r',offset=28,shape=(69,width))
    combined=np.zeros(width,dtype=np.int64)
    for copy,coefficient in enumerate(coefficients):
        if coefficient:combined+=coefficient*vectors[copy].astype(np.int64)
    assert np.any(combined)
    return combined,denominator,bound


def main():
    parser=argparse.ArgumentParser();parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args()
    bridge=json.loads(BRIDGE.read_text());assert bridge['passed']
    pair=BASE/f'theta15_second_lift_pair_j6_{args.target}_v1.json'
    seed,denominator,bound=weighted_seed()
    columns=columns_at_weight(14,6,SOURCE_TYPES['84'])
    assert len(columns)==len(seed)
    lookup={key:i for i,key in enumerate(columns)}
    print('weighted seed',len(seed),int(np.count_nonzero(seed)),flush=True)
    Q,terms,target,_=momentum.query(6,'84','84p',6,args.target,
                                    degree=14,pair_path_override=pair)
    print('query',terms,'keys',sum(map(len,Q.values())),flush=True)
    operators,dependent=extops.basis('84')
    rows=target['paired_invariant_target_dimension']
    values=[[0,0] for _ in range(rows)]
    calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,readings in by_key.items():
            for path,factor in operators[ext].items():
                assert 8%factor.denominator==0
                scaled_factor=int(factor*8)
                prior_map=momentum.adjoint_word(key,path)
                calls+=1;predecessors+=len(prior_map)
                for prior,orientation in prior_map.items():
                    col=lookup.get(prior)
                    if col is None:continue
                    coefficient=int(seed[col])*orientation*scaled_factor
                    if not coefficient:continue
                    for rowid,(re,im) in readings.items():
                        assert isinstance(re,int) and isinstance(im,int)
                        values[rowid][0]+=coefficient*re
                        values[rowid][1]+=coefficient*im
                        hits+=1
        if calls%1000<100:print('adjoint calls',calls,flush=True)
    rational=[[[Fraction(x,denominator*8).numerator,
                Fraction(x,denominator*8).denominator] for x in pair]
              for pair in values]
    out=BASE/f'theta12_j8_second_defect_j6_{args.target}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j8-second-defect-j6-v1',
            'passed':True,'target_radical_degree':6,'target_type':args.target,
            'target_rows_complex':rows,'nonzero_real_rows':sum(bool(pair[0][0]) for pair in rational),
            'nonzero_imaginary_rows':sum(bool(pair[1][0]) for pair in rational),
            'defect_rational_pairs':rational,
            'weighted_seed_nonzero_columns':int(np.count_nonzero(seed)),
            'weighted_seed_denominator':denominator,'signed_i64_bound':bound,
            'query_and_adjoint_counts':{'original_query_terms':terms,
                                        'distinct_abstract_query_keys':sum(map(len,Q.values())),
                                        'adjoint_calls':calls,'nonzero_predecessors':predecessors,
                                        'weighted_seed_hits':hits,'dependent_external_paths':dependent},
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (WITNESS,BRIDGE,BASIS,BINARY,pair,Path(__file__))},
            'boundary':'Exact second-order defect D1 C1 on one complete grade-six invariant target block. Does not test membership in the theta16 correction image.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'nonzero_real_rows':report['nonzero_real_rows'],
                      'nonzero_imaginary_rows':report['nonzero_imaginary_rows']}),flush=True)


if __name__=='__main__':main()
