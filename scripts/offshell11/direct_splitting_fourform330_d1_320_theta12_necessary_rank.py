#!/usr/bin/env python3
"""Exact coupled necessary first-lift rank on all 120 degree-twelve channels."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta12_lift_preflight.json'
OUT=BASE/'theta12_necessary_j012_rank.json'
BRANCHES=(('36','36'),('84','84p'),('84','84n'),('126','126'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):return Fraction(pair[0],pair[1])


def sector(j,label):
    return json.loads((BASE/f'theta11_pair_j{j}_{label}.json').read_text())


def main():
    pre=json.loads(PRE.read_text());assert pre['passed']
    blocks=[];target_labels=[];defect=[];bindings={str(PRE.relative_to(ROOT)):sha(PRE)}
    for j in range(3):
        for label in ('16','128'):
            expected=pre['theta11_target_by_radical_degree'][j][label]
            if not expected:continue
            path=BASE/f'theta11_pair_j{j}_{label}.json'
            data=sector(j,label);assert data['passed']
            assert data['paired_invariant_target_dimension']==(4 if label=='16' else 2)*expected
            start=len(defect)
            for i,(re,im) in enumerate(data['projected_momentum_values']):
                target_labels.extend([(j,label,i,'re'),(j,label,i,'im')])
                defect.extend((Fraction(re),Fraction(im)))
            blocks.append((j,label,start,len(defect)))
            bindings[str(path.relative_to(ROOT))]=sha(path)
    assert len(defect)==160
    source_labels=[];columns=[]
    for k in range(4):
        for label,branch in BRANCHES:
            expected=pre['theta12_source_by_radical_degree'][k][label]
            for copy in range(expected):
                source_labels.append((k,label,branch,copy))
                vector=[Fraction(0) for _ in defect]
                for j,tlabel,start,end in blocks:
                    if k not in (j,j+1):continue
                    path=BASE/f'theta12_adjoint_k{k}_{branch}_j{j}_{tlabel}.json'
                    data=json.loads(path.read_text())
                    assert data['passed'] and data['copies']==list(range(expected))
                    rows=data['projected_d0_values_rational_pairs'][copy]
                    assert 2*len(rows)==end-start
                    for i,(re,im) in enumerate(rows):
                        vector[start+2*i]=q(re);vector[start+2*i+1]=q(im)
                    bindings[str(path.relative_to(ROOT))]=sha(path)
                columns.append(vector)
    assert len(columns)==120
    matrix=[[columns[col][row] for col in range(120)] for row in range(160)]
    aug=[row+[defect[i]] for i,row in enumerate(matrix)]
    transform=[[Fraction(i==j) for j in range(160)] for i in range(160)]
    rank=0;pivots=[]
    for col in range(120):
        pivot=next((r for r in range(rank,160) if aug[r][col]),None)
        if pivot is None:continue
        aug[rank],aug[pivot]=aug[pivot],aug[rank]
        transform[rank],transform[pivot]=transform[pivot],transform[rank]
        value=aug[rank][col]
        aug[rank]=[x/value for x in aug[rank]]
        transform[rank]=[x/value for x in transform[rank]]
        for row in range(160):
            if row==rank or not aug[row][col]:continue
            factor=aug[row][col]
            aug[row]=[x-factor*y for x,y in zip(aug[row],aug[rank])]
            transform[row]=[x-factor*y for x,y in zip(transform[row],transform[rank])]
        pivots.append(col);rank+=1
    witness_row=next((r for r in range(rank,160) if aug[r][-1]),None)
    augmented_rank=rank+(witness_row is not None)
    separator=None
    if witness_row is not None:
        functional=transform[witness_row]
        assert all(sum(functional[i]*matrix[i][col] for i in range(160))==0
                   for col in range(120))
        response=sum(functional[i]*defect[i] for i in range(160))
        assert response==aug[witness_row][-1] and response
        separator={'support':[[target_labels[i],[v.numerator,v.denominator]]
                              for i,v in enumerate(functional) if v],
                   'defect_response':[response.numerator,response.denominator]}
    report={'schema':'direct-splitting-fourform330-theta12-necessary-j012-rank-v1',
            'passed':True,'source_columns':120,'target_real_rows':160,
            'source_labels':source_labels,'target_row_labels':target_labels,
            'matrix_rows':[[[v.numerator,v.denominator] for v in row] for row in matrix],
            'defect':[[v.numerator,v.denominator] for v in defect],
            'rank':rank,'augmented_rank':augmented_rank,'pivot_columns':pivots,
            'separator':separator,'bindings':bindings,
            'boundary':'Complete necessary invariant j0..2 quotient for the displayed degree-ten source and all k0..3 degree-twelve corrections. If rank augments, regular first lift is excluded. If not, full theta11 target including j3 spill and explicit correction remain open. Other degree-ten symbols are not tested.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'rank':rank,'augmented_rank':augmented_rank,
                      'separator_support':len(separator['support']) if separator else 0}))


if __name__=='__main__':main()
