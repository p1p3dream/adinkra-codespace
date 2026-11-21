#!/usr/bin/env python3
"""Exact k3/type126 correction rank on the complete j3 target singlet space."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_combined_rank as exact

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PATHS={
 '128':(BASE/'theta10_adjoint_k3_126_j3_128.json',BASE/'theta9_pair_j3_128.json'),
 '16':(BASE/'theta10_adjoint_k3_126_j3_16.json',BASE/'theta9_pair_j3_16_sector_v2.json'),
}
CONTROL=BASE/'theta10_adjoint_k3_126_j3_128_validation.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    labels=('128','16')
    data={label:tuple(json.loads(path.read_text()) for path in PATHS[label])
          for label in labels}
    control=json.loads(CONTROL.read_text())
    for label in labels:
        adj,pair=data[label]
        if not (adj['passed'] and pair['passed'] and adj['copies']==list(range(23))):
            raise AssertionError('complete source/target receipts')
    if data['128'][0]['projected_d0_values_rational_pairs'] != control['projected_d0_values_rational_pairs']:
        raise AssertionError('generic/specialized adjoint disagreement')
    columns=[]
    for copy in range(23):
        column=[]
        for label in labels:
            column.extend(Fraction(*number)
                          for pair in data[label][0]['projected_d0_values_rational_pairs'][copy]
                          for number in pair)
        columns.append(column)
    defect=[Fraction(value) for label in labels
            for pair in data[label][1]['projected_momentum_values']
            for value in pair]
    if len(defect)!=200 or any(len(column)!=200 for column in columns):
        raise AssertionError('j3 target dimension')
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
               for column in columns):raise AssertionError('separator')
        response=sum(value*defect[i] for i,value in functional.items())
        if not response:raise AssertionError('separator response')
        separator={'rows':[[i,*exact.encode(value)] for i,value in sorted(functional.items())],
                   'defect_response':exact.encode(response)}
    report={'schema':'direct-splitting-fourform330-theta10-k3-126-j3-full-rank-v1',
            'passed':True,'source_columns':23,'target_singlet_dimension':100,
            'real_imag_rows':200,'source_rank':rank,'defect_augmented_rank':augmented,
            'independent_source_copies':independent,
            'exact_left_separator':separator,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for label in labels for path in PATHS[label]}
                       | {str(CONTROL.relative_to(ROOT)):sha(CONTROL)},
            'boundary':'Complete j3 target sector but only k3/type126 theta10 source family. '
                       'Other k3 and k4 source families may cancel the displayed defect.'}
    out=BASE/'theta10_k3_126_j3_full_rank.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'source_rank':rank,'augmented_rank':augmented}),flush=True)


if __name__=='__main__':main()
