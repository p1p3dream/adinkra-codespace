#!/usr/bin/env python3
"""Exact grade-seven theta16 correction image on theta15 grade six."""
import argparse
import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as sector
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    columns_at_weight,SOURCE_TYPES)
from direct_splitting_fourform330_theta15_theta16_j6_active_hodge_bridge_v1 import (
    hodge,charge_signs)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
BRIDGE=BASE/'theta15_theta16_j6_active_hodge_bridge_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('target',choices=('16','128'))
    args=parser.parse_args();label='84' if args.branch.startswith('84') else args.branch
    bridge=json.loads(BRIDGE.read_text());assert bridge['passed']
    basis_path=BASE/f'theta14_first_lift_highest_compact_k7_{label}_v1.json'
    binary=basis_path.with_suffix('.bin')
    basis=json.loads(basis_path.read_text());assert basis['passed']
    assert basis['basis_binary_sha256']==sha(binary)
    with binary.open('rb') as f:
        magic,version,degree,k,width,nullity=struct.unpack('<8sIIIII',f.read(28))
    assert (magic,version,degree,k)==(b'B4BAS001',1,14,7)
    assert (width,nullity)==(basis['weight_columns'],basis['multiplicity'])
    vectors=np.memmap(binary,dtype='<i4',mode='r',offset=28,shape=(nullity,width))
    columns=columns_at_weight(14,7,SOURCE_TYPES[label])
    assert len(columns)==width
    lookup={key:i for i,key in enumerate(columns)}
    print('basis',width,nullity,flush=True)
    pair=BASE/f'theta15_second_lift_pair_j6_{args.target}_v1.json'
    Q,terms,target,_=sector.query(7,label,args.branch,6,args.target,
                                  degree=16,pair_path_override=pair)
    print('query',terms,'keys',sum(map(len,Q.values())),flush=True)
    operators,dependent=extops.basis(label)
    target_rows=target['paired_invariant_target_dimension']
    scale=16
    values=[[[0,0] for _ in range(target_rows)] for _ in range(nullity)]
    signs=charge_signs();calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,readings in by_key.items():
            for path,factor in operators[ext].items():
                assert scale%factor.denominator==0
                scaled=int(factor*scale)
                prior_map=sector.adjoint_word(key,path)
                calls+=1;predecessors+=len(prior_map)
                for (radical,active),orientation in prior_map.items():
                    old_active,hsign=hodge(active,signs)
                    col=lookup.get((radical,old_active))
                    if col is None:continue
                    coeffs=vectors[:,col]
                    for copy,coefficient in enumerate(coeffs):
                        factor_int=int(coefficient)*orientation*hsign*scaled
                        if not factor_int:continue
                        row=values[copy]
                        for rowid,(re,im) in readings.items():
                            assert isinstance(re,int) and isinstance(im,int)
                            row[rowid][0]+=factor_int*re
                            row[rowid][1]+=factor_int*im
                            hits+=1
        if calls%1000<100:print('adjoint calls',calls,flush=True)
    rational=[[[[Fraction(x,scale).numerator,Fraction(x,scale).denominator]
                for x in pair] for pair in column] for column in values]
    out=BASE/f'theta16_correction_k7_{args.branch}_j6_{args.target}_hodge_v2.json'
    report={'schema':'direct-splitting-fourform330-theta16-k7-j6-hodge-correction-v2',
            'passed':True,'source_radical_degree':7,'physical_branch':args.branch,
            'target_radical_degree':6,'target_type':args.target,
            'copies':nullity,'target_rows_complex':target_rows,
            'projected_d0_values_rational_pairs':rational,
            'query_and_adjoint_counts':{'original_query_terms':terms,
                                        'distinct_abstract_query_keys':sum(map(len,Q.values())),
                                        'adjoint_calls':calls,'nonzero_predecessors':predecessors,
                                        'highest_source_hits':hits,'dependent_external_paths':dependent},
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (BRIDGE,basis_path,binary,pair,Path(__file__))},
            'boundary':'Exact theta16 grade-seven correction image on one theta15 grade-six target block. A joint second-order membership test remains separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':nullity,'target_rows':target_rows,'hits':hits}),flush=True)


if __name__=='__main__':main()
