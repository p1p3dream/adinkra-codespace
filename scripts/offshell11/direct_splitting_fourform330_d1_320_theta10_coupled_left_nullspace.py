#!/usr/bin/env python3
"""Exact dual obstruction space of the coupled theta10 necessary image."""
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
MATRIX=BASE/'theta10_coupled_necessary_matrix.json.gz'
RANK=BASE/'theta10_coupled_necessary_rank.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rank_receipt=json.loads(RANK.read_text())
    matrix=json.loads(gzip.open(MATRIX,'rt').read())
    if sha(MATRIX)!=rank_receipt['matrix_payload_sha256']:
        raise AssertionError('matrix binding')
    columns=[]
    for column in matrix['columns']:
        row={i//2:Fraction(n,d) for i,n,d in column}
        if len(row)!=len(column) or any(i%2 for i,n,d in column):
            raise AssertionError('real-form row ABI')
        columns.append(row)
    defect={i//2:Fraction(*value) for i,value in enumerate(matrix['defect'])
            if value[0]}
    if any(i%2 and value[0] for i,value in enumerate(matrix['defect'])):
        raise AssertionError('real-form defect ABI')
    pivots={}
    for column in columns:
        row=dict(column)
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                scale=row[lead]
                pivots[lead]={i:value/scale for i,value in row.items()}
                break
            scale=row[lead]
            for i,value in old.items():
                next_value=row.get(i,0)-scale*value
                if next_value:row[i]=next_value
                else:row.pop(i,None)
    if len(pivots)!=rank_receipt['source_rank']:
        raise AssertionError('independent rational rank')
    free=[i for i in range(372) if i not in pivots]
    if len(free)!=12:raise AssertionError('left nullity')
    separators=[]
    for free_row in free:
        functional={free_row:Fraction(1)}
        for pivot in sorted((p for p in pivots if p<free_row),reverse=True):
            vector=pivots[pivot]
            value=-sum(weight*vector.get(i,0)
                       for i,weight in functional.items() if i>pivot)
            if value:functional[pivot]=value
        if any(sum(weight*column.get(i,0)
                   for i,weight in functional.items()) for column in columns):
            raise AssertionError(('source dual identity',free_row))
        response=sum(weight*defect.get(i,0) for i,weight in functional.items())
        separators.append({'free_complex_row':free_row,
                           'support':len(functional),
                           'weights':[[i,v.numerator,v.denominator]
                                      for i,v in sorted(functional.items())],
                           'fixed_defect_response':[response.numerator,
                                                    response.denominator]})
    out=BASE/'theta10_coupled_left_nullspace.json'
    payload={'schema':'direct-splitting-fourform330-theta10-coupled-left-nullspace-v1',
             'passed':True,'source_channels':len(columns),'target_complex_rows':372,
             'source_rank':len(pivots),'left_nullity':len(free),
             'free_complex_rows':free,'separators':separators,
             'bindings':{str(MATRIX.relative_to(ROOT)):sha(MATRIX),
                         str(RANK.relative_to(ROOT)):sha(RANK)},
             'boundary':'Exact dual of the complete 444-column j3/j4/j5 necessary '
                        'theta10 image. Momentum pullback to the complete theta8 '
                        'symbol source and off-support target equations remain open.'}
    out.write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'left_nullity':len(free),'free_rows':free,
                      'defect_nonzero_responses':sum(bool(v['fixed_defect_response'][0])
                                                     for v in separators)}),flush=True)


if __name__=='__main__':main()
