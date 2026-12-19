#!/usr/bin/env python3
"""Exact theta14 correction image on one theta13 first-lift target sector."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as sector

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_character_preflight_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3,4))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('j',type=int,choices=(1,2,3,4))
    parser.add_argument('target',choices=('16','128'))
    parser.add_argument('--no-mutation',action='store_true')
    args=parser.parse_args()
    if args.k not in (args.j,args.j+1):raise AssertionError('radical support')
    label='84' if args.branch.startswith('84') else args.branch
    highest=BASE/f'theta14_first_lift_highest_k{args.k}_{label}_v1.json'
    source=json.loads(highest.read_text())
    pre=json.loads(PRE.read_text())
    count=pre['radical_graded_counts']['theta14_correction_source'][args.k][label]
    assert source['passed'] and source['multiplicity']==count
    copies=list(range(count))
    pair=BASE/f'theta13_first_lift_pair_j{args.j}_{args.target}_v1.json'
    values,counts,_,_=sector.calculate(args.k,label,args.branch,args.j,args.target,copies,
                                       degree=14,pair_path_override=pair)
    mutation=None
    if not args.no_mutation:
        wrong,_,_,_=sector.calculate(args.k,label,args.branch,args.j,args.target,copies,
                                    wrong_pairing=True,degree=14,pair_path_override=pair)
        mutation=next(({'copy':copy,'row':i,
                        'paired':[[x.numerator,x.denominator] for x in values[copy][i]],
                        'unpaired':[[x.numerator,x.denominator] for x in wrong[copy][i]]}
                       for copy in copies for i in range(len(values[copy]))
                       if values[copy][i]!=wrong[copy][i]),None)
    out=BASE/f'theta14_correction_k{args.k}_{args.branch}_j{args.j}_{args.target}_v1.json'
    report={'schema':'direct-splitting-fourform330-theta14-correction-sector-v1',
            'passed':True,'source_radical_degree':args.k,'branch':args.branch,
            'target_radical_degree':args.j,'target_type':args.target,
            'copies':copies,'query_and_adjoint_counts':counts,
            'projected_d0_values_rational_pairs':[
                [[[x.numerator,x.denominator] for x in pair] for pair in column]
                for column in values],
            'unpaired_hodge_mutation_first_difference':mutation,
            'unpaired_hodge_mutation_tested':not args.no_mutation,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (PRE,highest,pair)},
            'boundary':'One exact correction-image block. Complete correction family, momentum defect and first-lift membership remain separate.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'copies':len(copies),'counts':counts}),flush=True)


if __name__=='__main__':main()
