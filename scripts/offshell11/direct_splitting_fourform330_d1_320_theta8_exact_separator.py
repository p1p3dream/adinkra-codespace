#!/usr/bin/env python3
"""Try to certify one theta-six witness obstruction by a rational row functional."""
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_selected_image as selected

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta8_exact_separator.json'
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load():
    seen={};bindings={}
    for path in sorted(BASE.glob('theta8_selected_k*_*.json')):
        receipt=json.loads(path.read_text())
        if receipt.get('schema')!='direct-splitting-fourform330-320-theta8-selected-image-v1':
            continue
        payload=ROOT/receipt['payload']
        if sha(payload)!=receipt['payload_sha256']:raise AssertionError('payload hash')
        bindings[str(path.relative_to(ROOT))]=sha(path)
        with gzip.open(payload,'rt') as handle:records=json.load(handle)['columns']
        for record in records:
            label=(record['k'],record['branch'],record['copy'])
            col={(a,alpha,mask,z):value
                 for a,alpha,mask,re,im in record['rows']
                 for z,value in enumerate((re,im)) if value}
            if label in seen and col!=seen[label]:raise AssertionError('duplicate mismatch')
            seen[label]=col
    structural=BASE/'theta8_structural_support.json'
    coverage=json.loads(structural.read_text())['possible_residual_coordinates']
    bindings[str(structural.relative_to(ROOT))]=sha(structural)
    counts={2:32,3:57,4:66,5:57}
    for k in counts:
        for label in ('36','84','126'):
            if coverage[str(k)][label]:continue
            highest=BASE/f'theta8_highest_k{k}_{label}.json'
            data=json.loads(highest.read_text())
            bindings[str(highest.relative_to(ROOT))]=sha(highest)
            branches=('84p','84n') if label=='84' else (label,)
            for branch in branches:
                for copy in range(data['multiplicity']):
                    key=(k,branch,copy)
                    if key in seen and seen[key]:raise AssertionError('structural zero')
                    seen[key]={}
    if {k:sum(label[0]==k for label in seen) for k in counts}!=counts:
        raise AssertionError('incomplete necessary 212-channel screen')
    return [seen[key] for key in sorted(seen)],sorted(seen),bindings


def modular_basis(columns,residual):
    basis={};pivots=[];chosen=[]
    for j,col in enumerate(columns):
        row={key:value%PRIME for key,value in col.items() if value%PRIME}
        while row:
            pivot=min(row);old=basis.get(pivot)
            if old is None:
                inv=pow(row[pivot],-1,PRIME)
                basis[pivot]={key:value*inv%PRIME for key,value in row.items()}
                pivots.append(pivot);chosen.append(j);break
            factor=row[pivot]
            row={key:(row.get(key,0)-factor*old.get(key,0))%PRIME
                 for key in row.keys()|old.keys()}
            row={key:value for key,value in row.items() if value}
    row={key:value%PRIME for key,value in residual.items() if value%PRIME}
    while row:
        pivot=min(row);old=basis.get(pivot)
        if old is None:return pivots,chosen,pivot
        factor=row[pivot]
        row={key:(row.get(key,0)-factor*old.get(key,0))%PRIME
             for key in row.keys()|old.keys()}
        row={key:value for key,value in row.items() if value}
    return pivots,chosen,None


def solve(pivots,chosen,extra,columns):
    n=len(pivots)
    matrix=[[Fraction(columns[j].get(pivot,0)) for pivot in pivots]
            +[-Fraction(columns[j].get(extra,0))] for j in chosen]
    for pivot in range(n):
        row=next((r for r in range(pivot,n) if matrix[r][pivot]),None)
        if row is None:raise AssertionError(('singular exact pivot block',pivot))
        matrix[pivot],matrix[row]=matrix[row],matrix[pivot]
        scale=matrix[pivot][pivot]
        for col in range(pivot,n+1):matrix[pivot][col]/=scale
        for row in range(pivot+1,n):
            factor=matrix[row][pivot]
            if factor:
                for col in range(pivot,n+1):
                    matrix[row][col]-=factor*matrix[pivot][col]
    answer=[Fraction(0)]*n
    for row in range(n-1,-1,-1):
        answer[row]=matrix[row][n]-sum(matrix[row][col]*answer[col]
                                       for col in range(row+1,n))
    answer.append(Fraction(1))
    denominator=math.lcm(*(x.denominator for x in answer))
    integer=[int(x*denominator) for x in answer]
    divisor=math.gcd(*integer)
    return [x//divisor for x in integer]


def main():
    columns,labels,bindings=load()
    rows,_,_=selected.screen_rows()
    residual={(a,alpha,mask,z):value for a,alpha,mask,re,im in rows
              for z,value in enumerate((re,im)) if value}
    pivots,chosen,extra=modular_basis(columns,residual)
    if extra is None:
        report={'schema':'direct-splitting-fourform330-320-theta8-exact-separator-v1',
                'passed':False,'reason':'selected residual lies in modular source image',
                'source_modular_rank':len(chosen)}
    else:
        support=pivots+[extra]
        coefficients=solve(pivots,chosen,extra,columns)
        violations=[labels[j] for j,col in enumerate(columns)
                    if sum(value*col.get(key,0)
                           for key,value in zip(support,coefficients))]
        response=sum(value*residual.get(key,0)
                     for key,value in zip(support,coefficients))
        report={'schema':'direct-splitting-fourform330-320-theta8-exact-separator-v1',
                'passed':not violations and response!=0,
                'source_modular_rank':len(chosen),
                'augmented_modular_rank':len(chosen)+1,
                'rows':[list(key) for key in support],
                'integer_functional':coefficients,
                'source_violation_labels':[list(x) for x in violations[:10]],
                'source_violation_count':len(violations),
                'residual_response':response,
                'maximum_functional_coefficient':max(map(abs,coefficients)),
                'bindings':bindings,'residual_sha256':sha(selected.RESIDUAL),
                'boundary':'If passed, this exact integer functional annihilates all 212 selected-row source columns and detects the residual of ONE FIXED scalar-positive theta-six symbol vector. It excludes a degree-eight correction to that vector, not every theta-six scalar-positive combination or higher-leading source. The 108 structurally zero columns are included only on residual support; full off-support equality remains a separate condition.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'passed':report['passed'],
                      'rank':report['source_modular_rank'],
                      'response':report.get('residual_response'),
                      'violations':report.get('source_violation_count')}),flush=True)


if __name__=='__main__':main()
