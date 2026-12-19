#!/usr/bin/env python3
"""Exact theta10 j2 scalar coordinate for all relevant theta12 source sectors."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_scalar_all_sector as sector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta12_scalar_target_theta10_j2_basis_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(2,3,4))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    target=json.loads(TARGET.read_text())
    assert target['passed'] and target['invariant_dimension']==1
    pivot=target['coordinate_mask']
    highest=BASE/f'theta12_source_highest_fast_k{args.k}_{label}.json'
    if not highest.exists():highest=BASE/f'theta12_source_highest_k{args.k}_{label}.json'
    source=json.loads(highest.read_text())
    assert source['passed']
    copies=list(range(source['multiplicity']))
    values,counts,_=sector.calculate(2,args.k,label,args.branch,copies,
                                      degree=12,masks_override=[pivot])
    assert len(values)==len(copies) and all(len(x)==1 for x in values)
    out=BASE/f'theta12_j2_scalar_source_k{args.k}_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j2-scalar-source-v1',
            'passed':True,'target_radical_degree':2,'source_radical_degree':args.k,
            'branch':args.branch,'copies':copies,'query_and_adjoint_counts':counts,
            'physical_pivot_value':target['coordinate_value'],
            'scalar_pivot_values_rational_pairs':[
                [[x.numerator,x.denominator] for x in value[0]] for value in values],
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in (TARGET,highest)},
            'boundary':'Exact scalar pivot response on one source sector, not yet normalized by target pivot value or tested on symbol/first-lift kernels.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'nonzero':sum(any(part[0] for part in pair)
                                                         for pair in report['scalar_pivot_values_rational_pairs']),
                      'hits':counts['highest_source_hits']}),flush=True)


if __name__=='__main__':main()
