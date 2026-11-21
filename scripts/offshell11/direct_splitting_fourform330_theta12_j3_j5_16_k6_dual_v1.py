#!/usr/bin/env python3
"""Contract k6 theta14 corrections against both exact partial j3 scalar identities."""
import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as sector
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops
from direct_splitting_fourform330_theta12_first_lift_compact_reconstruct_v1 import (
    read_compact,columns_at_weight,SOURCE_TYPES)

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
IDENTITY=BASE/'theta12_j3_j5_16_partial_exact_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('--copies',type=int,nargs='+')
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    highest_path=BASE/f'theta14_first_lift_highest_compact_k6_{label}_v1.json'
    binary=BASE/f'theta14_first_lift_highest_compact_k6_{label}_v1.bin'
    highest=json.loads(highest_path.read_text())
    assert highest['passed'] and highest['basis_binary_sha256']==sha(binary)
    compact=read_compact(binary)
    assert compact['degree']==14 and compact['k']==6
    columns=columns_at_weight(14,6,SOURCE_TYPES[label])
    assert len(columns)==compact['width']
    lookup={key:i for i,key in enumerate(columns)}
    identity=json.loads(IDENTITY.read_text())
    assert identity['passed'] and len(identity['two_scalar_row_identities'])==2
    weights=[[Fraction(0)]*208 for _ in range(2)]
    for coordinate,entry in enumerate(identity['two_scalar_row_identities']):
        for row,numerator,denominator in entry['terms']:
            if row>=1860:weights[coordinate][row-1860]=Fraction(numerator,denominator)
    assert all(any(row) for row in weights)
    pair=BASE/'theta13_first_lift_pair_j5_16_v1.json'
    Q,terms,target,_=sector.query(6,label,args.branch,5,'16',degree=14,
                                   pair_path_override=pair)
    assert target['paired_invariant_target_dimension']==104
    operators,dependent=extops.basis(label)
    selected=(args.copies if args.copies is not None else list(range(compact['nullity'])))
    assert len(set(selected))==len(selected) and all(0<=copy<compact['nullity'] for copy in selected)
    responses=[[Fraction(0)]*2 for _ in selected]
    adjoint_calls=predecessors=hits=0
    for ext,by_key in Q.items():
        for key,rows in by_key.items():
            contracted=[sum(weights[coordinate][2*rowid]*re+
                            weights[coordinate][2*rowid+1]*im
                            for rowid,(re,im) in rows.items())
                        for coordinate in range(2)]
            if not any(contracted):continue
            for path,opfactor in operators[ext].items():
                prior_map=sector.adjoint_word(key,path)
                adjoint_calls+=1;predecessors+=len(prior_map)
                for prior,orientation in prior_map.items():
                    col=lookup.get(prior)
                    if col is None:continue
                    factor=opfactor*orientation
                    for local,copy in enumerate(selected):
                        vector=compact['vectors'][copy]
                        coefficient=vector[col]
                        if not coefficient:continue
                        for coordinate,value in enumerate(contracted):
                            if value:
                                responses[local][coordinate]+=factor*coefficient*value
                                hits+=1
    suffix=('_selected_'+ '_'.join(map(str,selected)) if args.copies is not None else '')
    out=BASE/f'theta12_j3_j5_16_k6_dual_{args.branch}{suffix}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j3-j5-16-k6-dual-v1',
            'passed':True,'branch':args.branch,'copies':selected,
            'total_copies':compact['nullity'],
            'identity_coordinates':2,'target_complex_rows':104,
            'dual_responses':[[[x.numerator,x.denominator] for x in row]
                              for row in responses],
            'nonzero_copies':sum(any(row) for row in responses),
            'query_and_adjoint_counts':{'original_query_terms':terms,
                                        'adjoint_calls':adjoint_calls,
                                        'nonzero_predecessors':predecessors,
                                        'contracted_highest_hits':hits,
                                        'dependent_external_paths':dependent},
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (IDENTITY,highest_path,binary,pair)},
            'boundary':'Two exact partial scalar identities tested on one k6 correction branch. Nonzero response invalidates that chosen identity, not a proof that no alternative identity exists.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(selected),'nonzero':report['nonzero_copies'],
                      'hits':hits}))


if __name__=='__main__':main()
