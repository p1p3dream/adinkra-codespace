#!/usr/bin/env python3
"""Exact lowest scalar response for theta12 fourform source sectors."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_scalar_all_sector as sector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('--no-mutation',action='store_true')
    args=parser.parse_args()
    label='84' if args.branch.startswith('84') else args.branch
    target=json.loads(TARGET.read_text())
    if (not target['passed'] or target['invariant_dimension']!=1 or
            target['target_theta_degree']!=10 or target['radical_degree']!=1 or
            target['coordinate_value']!=[1,0]):
        raise AssertionError('scalar target contract')
    pivot=target['coordinate_mask']
    source_path=BASE/f'theta12_source_highest_fast_k{args.k}_{label}.json'
    if not source_path.exists():source_path=BASE/f'theta12_source_highest_k{args.k}_{label}.json'
    source=json.loads(source_path.read_text())
    if not source['passed']:raise AssertionError('source highest')
    copies=list(range(source['multiplicity']))
    values,counts,highest=sector.calculate(1,args.k,label,args.branch,copies,
                                              degree=12,masks_override=[pivot])
    if len(values)!=len(copies) or any(len(value)!=1 for value in values):
        raise AssertionError('scalar value width')
    mutation=None
    if not args.no_mutation:
        wrong,_,_=sector.calculate(1,args.k,label,args.branch,copies,
                                     wrong_pairing=True,degree=12,masks_override=[pivot])
        mutation=next(({'copy':i,'paired':str(values[i][0]),
                        'unpaired':str(wrong[i][0])}
                       for i in copies if values[i]!=wrong[i]),None)
    out=BASE/f'theta12_j1_scalar_source_k{args.k}_{args.branch}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta12-j1-scalar-source-v1',
            'passed':True,'theta_source_degree':12,'theta_target_degree':10,
            'target_radical_degree':1,'source_radical_degree':args.k,
            'source_type':label,'physical_branch':args.branch,'copies':copies,
            'scalar_values_rational_pairs':[
                [[x.numerator,x.denominator] for x in value[0]] for value in values],
            'query_and_adjoint_counts':counts,
            'unpaired_hodge_mutation_first_difference':mutation,
            'unpaired_hodge_mutation_tested':not args.no_mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (TARGET,highest)},
            'boundary':'Exact scalar pivot coordinate for this source sector only. Symbol compatibility and first-lift obstruction remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'nonzero':sum(any(x[0] for x in pair)
                                                      for pair in report['scalar_values_rational_pairs']),
                      'counts':counts}),flush=True)


if __name__=='__main__':main()
