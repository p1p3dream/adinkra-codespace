#!/usr/bin/env python3
"""Fast modular preflight for the coupled j3/j4/j5 theta10 image."""
import json
import argparse
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SECTORS=((3,'128'),(3,'16'),(4,'128'),(4,'16'),(5,'128'),(5,'16'))


def target_path(j,label):
    return (BASE/'theta9_pair_j3_128.json' if (j,label)==(3,'128')
            else BASE/f'theta9_pair_j{j}_{label}_sector_v2.json')


def rank(columns,prime):
    pivots={}
    for column in columns:
        row={index:value%prime for index,value in enumerate(column) if value%prime}
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                inverse=pow(row[lead],-1,prime)
                pivots[lead]={i:value*inverse%prime for i,value in row.items()}
                break
            factor=row[lead]
            for i,value in old.items():
                next_value=(row.get(i,0)-factor*value)%prime
                if next_value:row[i]=next_value
                else:row.pop(i,None)
    return len(pivots)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--allow-missing',action='store_true')
    args=parser.parse_args()
    target={sector:json.loads(target_path(*sector).read_text()) for sector in SECTORS}
    pre=json.loads((BASE/'theta10_lift_preflight.json').read_text())
    defect=[value[0] for sector in SECTORS
            for value in target[sector]['projected_momentum_values']]
    if len(defect)!=372:raise AssertionError('target width')
    columns=[];labels=[]
    for k in (3,4,5,6):
        for branch in ('126','84p','84n','36'):
            external='84' if branch.startswith('84') else branch
            expected=pre['theta10_source_by_radical_degree'][k][external]
            data={}
            paths=[BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{label}.json'
                   for j,label in SECTORS if j in (k-1,k)]
            if args.allow_missing and any(not path.exists() for path in paths):continue
            for sector in SECTORS:
                j,label=sector
                if j not in (k-1,k):continue
                item=json.loads((BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{label}.json').read_text())
                if item['copies']!=list(range(expected)):raise AssertionError('copy completeness')
                data[sector]=item['projected_d0_values_rational_pairs']
            for copy in range(expected):
                column=[]
                for sector in SECTORS:
                    if sector in data:
                        for real,imag in data[sector][copy]:
                            if real[1]!=1 or imag!=[0,1]:
                                raise AssertionError('integer real-form ABI')
                            column.append(real[0])
                    else:column.extend([0]*target[sector]['paired_invariant_target_dimension'])
                if len(column)!=372:raise AssertionError('source width')
                columns.append(column);labels.append([k,branch,copy])
    if not args.allow_missing and len(columns)!=444:
        raise AssertionError('source character')
    for prime in (65521,65537,65539):
        source=rank(columns,prime)
        augmented=rank(columns+[defect],prime)
        print(json.dumps({'prime':prime,'source_rank':source,
                          'augmented_rank':augmented,'source_channels':len(columns),
                          'target_singlets':372}),flush=True)


if __name__=='__main__':main()
