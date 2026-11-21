#!/usr/bin/env python3
"""Exact j3 target rank for all k3 theta10 source families."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_combined_rank as exact

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
BRANCHES=('126','84p','84n','36')
TYPES=('128','16')


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source={}
    bindings={}
    for branch in BRANCHES:
        for typ in TYPES:
            path=BASE/f'theta10_adjoint_k3_{branch}_j3_{typ}.json'
            data=json.loads(path.read_text())
            if not data['passed'] or data['target_radical_degree']!=3 or data['target_type']!=typ:
                raise AssertionError('source sector')
            source[branch,typ]=data
            bindings[str(path.relative_to(ROOT))]=sha(path)
    targets={}
    for typ in TYPES:
        path=(BASE/'theta9_pair_j3_128.json' if typ=='128'
              else BASE/'theta9_pair_j3_16_sector_v2.json')
        targets[typ]=json.loads(path.read_text())
        bindings[str(path.relative_to(ROOT))]=sha(path)
    columns=[];labels=[]
    for branch in BRANCHES:
        copies=source[branch,'128']['copies']
        if copies!=source[branch,'16']['copies']:
            raise AssertionError('copy alignment')
        for local,copy in enumerate(copies):
            column=[Fraction(*number)
                    for typ in TYPES
                    for pair in source[branch,typ]['projected_d0_values_rational_pairs'][local]
                    for number in pair]
            if len(column)!=200:raise AssertionError('target size')
            columns.append(column);labels.append([branch,copy])
    defect=[Fraction(value) for typ in TYPES
            for pair in targets[typ]['projected_momentum_values']
            for value in pair]
    rank,independent=exact.rank(columns)
    augmented,_=exact.rank(columns+[defect])
    basis=[columns[i] for i in independent]
    _,pivot_rows=exact.rank([[column[row] for column in basis] for row in range(200)])
    pivot_rows=pivot_rows[:rank]
    separator=None
    if augmented>rank:
        square=[[basis[j][i] for j in range(rank)] for i in pivot_rows]
        coeffs=exact.solve_square(square,[defect[i] for i in pivot_rows])
        row=next(i for i in range(200)
                 if defect[i]!=sum(coeffs[j]*basis[j][i] for j in range(rank)))
        dual=exact.solve_square([[basis[j][i] for i in pivot_rows] for j in range(rank)],
                                [basis[j][row] for j in range(rank)])
        functional={row:Fraction(1)}
        for i,value in zip(pivot_rows,dual):
            functional[i]=functional.get(i,0)-value
        functional={i:value for i,value in functional.items() if value}
        if any(sum(value*column[i] for i,value in functional.items())
               for column in columns):raise AssertionError('separator source')
        response=sum(value*defect[i] for i,value in functional.items())
        if not response:raise AssertionError('separator defect')
        separator={'rows':[[i,*exact.encode(value)] for i,value in sorted(functional.items())],
                   'defect_response':exact.encode(response)}
    if len(columns)!=78:raise AssertionError('complete k3 physical source count')
    report={'schema':'direct-splitting-fourform330-theta10-k3-complete-j3-rank-v1',
            'passed':True,'source_columns':len(columns),'source_labels':labels,
            'target_singlet_dimension':100,'real_imag_rows':200,
            'source_rank':rank,'defect_augmented_rank':augmented,
            'independent_source_labels':[labels[i] for i in independent],
            'source_pivot_rows':pivot_rows,'exact_left_separator':separator,
            'bindings':bindings,
            'boundary':'Complete j3 target and all78 k3 theta10 source channels. '
                       'All k4 source channels remain open, so this does not decide '
                       'the full theta10 first momentum lift.'}
    out=BASE/'theta10_k3_all78_j3_rank.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'source_rank':rank,'augmented_rank':augmented,
                      'separator_rows':len(separator['rows']) if separator else 0}),flush=True)


if __name__=='__main__':main()
