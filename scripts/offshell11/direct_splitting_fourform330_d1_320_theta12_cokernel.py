#!/usr/bin/env python3
"""Exact three-dimensional real invariant cokernel of the necessary lift map."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta12_necessary_j012_rank.json'
OUT=BASE/'theta12_necessary_j012_cokernel.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):return Fraction(*pair)


def main():
    data=json.loads(SOURCE.read_text());assert data['passed']
    indices=[i for i,label in enumerate(data['target_row_labels']) if label[-1]=='re']
    assert len(indices)==80
    matrix=[[q(v) for v in data['matrix_rows'][i]] for i in indices]
    defect=[q(data['defect'][i]) for i in indices]
    labels=[data['target_row_labels'][i] for i in indices]
    assert all(not any(q(v) for v in data['matrix_rows'][i])
               for i,label in enumerate(data['target_row_labels']) if label[-1]=='im')
    rows=[list(row) for row in matrix]
    transform=[[Fraction(i==j) for j in range(80)] for i in range(80)]
    rank=0
    for col in range(120):
        pivot=next((r for r in range(rank,80) if rows[r][col]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        transform[rank],transform[pivot]=transform[pivot],transform[rank]
        value=rows[rank][col]
        rows[rank]=[x/value for x in rows[rank]]
        transform[rank]=[x/value for x in transform[rank]]
        for r in range(80):
            if r==rank or not rows[r][col]:continue
            factor=rows[r][col]
            rows[r]=[x-factor*y for x,y in zip(rows[r],rows[rank])]
            transform[r]=[x-factor*y for x,y in zip(transform[r],transform[rank])]
        rank+=1
    assert rank==77 and all(not any(row) for row in rows[rank:])
    cokernel=[]
    for vector in transform[rank:]:
        assert all(sum(vector[i]*matrix[i][col] for i in range(80))==0
                   for col in range(120))
        value=sum(vector[i]*defect[i] for i in range(80))
        cokernel.append({'support':[[labels[i],[v.numerator,v.denominator]]
                                      for i,v in enumerate(vector) if v],
                         'defect_response':[value.numerator,value.denominator]})
    assert len(cokernel)==3 and any(x['defect_response'][0] for x in cokernel)
    report={'schema':'direct-splitting-fourform330-theta12-necessary-cokernel-v1',
            'passed':True,'source_rank':rank,'target_real_dimension':80,
            'cokernel_dimension':3,'basis':cokernel,
            'bindings':{str(SOURCE.relative_to(ROOT)):sha(SOURCE)},
            'boundary':'Exact real invariant necessary cokernel. It is not yet pulled back through momentum on all degree-ten sources; source/target ABI independent audit remains separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'supports':[len(x['support']) for x in cokernel],
                      'defect_responses':[x['defect_response'] for x in cokernel]}))


if __name__=='__main__':main()
