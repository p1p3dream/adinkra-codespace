#!/usr/bin/env python3
"""Exact necessary degree-twelve correction for the 42-term j1-scalar source."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
MATRIX=BASE/'theta12_necessary_j012_rank.json'
LEADING=BASE/'theta10_scalar_j01_rowspace.json'
OUT=BASE/'theta12_j012_42term_correction_solution.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):return Fraction(*pair)


def main():
    matrix=json.loads(MATRIX.read_text());leading=json.loads(LEADING.read_text())
    assert matrix['passed'] and leading['passed']
    labels=[tuple(x) for x in matrix['target_row_labels']]
    row_index={label:i for i,label in enumerate(labels)}
    b=[Fraction(0) for _ in labels]
    paths=[MATRIX,LEADING]
    witness=leading['scalar_j1_normalized_kernel_witness']['support']
    for source,num,den in witness:
        k,label,branch,copy=leading['source_labels'][source]
        if k>2:continue
        weight=Fraction(num,den)
        for target in ('16','128'):
            path=BASE/f'theta10_momentum_pullback_k{k}_{branch}_j{k}_{target}.json'
            if not path.exists():continue
            data=json.loads(path.read_text());paths.append(path)
            values=data['projected_momentum_values_rational_pairs'][copy]
            for t,(re,im) in enumerate(values):
                b[row_index[(k,target,t,'re')]]+=weight*q(re)
                b[row_index[(k,target,t,'im')]]+=weight*q(im)
    A=[[q(v) for v in row] for row in matrix['matrix_rows']]
    assert len(A)==len(b)==160 and all(len(row)==120 for row in A)
    aug=[row+[-b[i]] for i,row in enumerate(A)]
    rank=0;pivots=[]
    for col in range(120):
        pivot=next((r for r in range(rank,160) if aug[r][col]),None)
        if pivot is None:continue
        aug[rank],aug[pivot]=aug[pivot],aug[rank]
        value=aug[rank][col]
        aug[rank]=[x/value for x in aug[rank]]
        for row in range(160):
            if row==rank or not aug[row][col]:continue
            factor=aug[row][col]
            aug[row]=[x-factor*y for x,y in zip(aug[row],aug[rank])]
        pivots.append(col);rank+=1
    assert rank==matrix['rank']==77
    assert all(not any(row[:120]) and not row[120] for row in aug[rank:])
    solution=[Fraction(0) for _ in range(120)]
    for r,col in enumerate(pivots):solution[col]=aug[r][-1]
    assert all(sum(A[i][j]*solution[j] for j in range(120))==-b[i]
               for i in range(160))
    report={'schema':'direct-splitting-fourform330-theta12-j012-42term-solution-v1',
            'passed':True,'leading_source_terms':len(witness),
            'necessary_target_real_rows':160,'correction_source_columns':120,
            'correction_rank':rank,'leading_scalar_j1':[1,1],
            'momentum_defect':[[v.numerator,v.denominator] for v in b],
            'correction_support':[[matrix['source_labels'][i],[v.numerator,v.denominator]]
                                  for i,v in enumerate(solution) if v],
            'correction_support_count':sum(bool(v) for v in solution),
            'exact_all_row_residual_zero':True,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in set(paths)},
            'boundary':'Exact solution of complete necessary j0..2 invariant target projection only. The leading k3 momentum defect and correction k3 induced j3 spill, other target grades, regular full lift, C_sigma and physical quotient remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'support':report['correction_support_count'],
                      'defect_nonzero':sum(bool(v) for v in b)}))


if __name__=='__main__':main()
