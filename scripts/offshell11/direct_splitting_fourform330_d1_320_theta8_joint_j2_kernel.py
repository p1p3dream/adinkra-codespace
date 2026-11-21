#!/usr/bin/env python3
"""Exact scalar-positive syzygies on central selected plus j2 selected rows."""
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta8_leading_selected_kernel as central

ROOT=Path(__file__).resolve().parents[2]
BASE=central.BASE
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load():
    order,columns,inputs,duplicates=central.load()
    if len(order)!=180:raise AssertionError('central incomplete')
    receipts={}
    j2={}
    for k in (2,3):
        path=BASE/f'theta8_leading_outer_k{k}_screen.json'
        report=json.loads(path.read_text())
        if not report['passed'] or report['k']!=k:
            raise AssertionError('j2 response')
        receipts[k]=path
        for key,values in zip(report['source_keys'],report['column_values']):
            label,copy,branch=key
            full_key=(k,branch,copy)
            sparse={}
            for row,pair in enumerate(values):
                for part,value in enumerate(pair):
                    x=Fraction(*value)
                    if x:sparse[8000+2*row+part]=x
            if full_key in j2:raise AssertionError('duplicate key')
            j2[full_key]=sparse
    result=[]
    for key,(sparse,L) in zip(order,columns):
        x=dict(sparse);x.update(j2.get(key,{}))
        result.append((x,L))
    for key in sorted(j2):
        if key[0]==2:
            order.append(key)
            result.append((j2[key],(Fraction(0),Fraction(0))))
    if len(result)!=212:raise AssertionError('joint size')
    return order,result,[*inputs,*receipts.values()],duplicates


def modular_basis(columns):
    pivots={};basis=[]
    for col,(sparse,_) in enumerate(columns):
        vector=[0]*8200
        for row,value in sparse.items():
            vector[row]=value.numerator*pow(value.denominator,-1,PRIME)%PRIME
        for pivot in sorted(pivots):
            scale=vector[pivot]
            if scale:
                base=pivots[pivot]
                for j in range(pivot,8200):
                    vector[j]=(vector[j]-scale*base[j])%PRIME
        pivot=next((j for j,x in enumerate(vector) if x),None)
        if pivot is None:continue
        inverse=pow(vector[pivot],-1,PRIME)
        pivots[pivot]=[x*inverse%PRIME if j>=pivot else 0
                       for j,x in enumerate(vector)]
        basis.append(col)
    return basis,sorted(pivots)


def main():
    order,columns,inputs,duplicates=load()
    basis,pivot_rows=modular_basis(columns)
    if len(basis)!=83:raise AssertionError(('rank drift',len(basis)))
    matrix_mod=[[value.numerator*pow(value.denominator,-1,PRIME)%PRIME
                 for col in basis
                 for value in [columns[col][0].get(row,Fraction(0))]]
                for row in pivot_rows]
    chosen=[];residues=[]
    for col,(sparse,L) in enumerate(columns):
        if col in basis:continue
        rhs=[sparse.get(row,Fraction(0)) for row in pivot_rows]
        x=central.solve_mod(matrix_mod,[v.numerator*pow(v.denominator,-1,PRIME)%PRIME
                                         for v in rhs])
        delta=[]
        for j in range(2):
            value=L[j]-sum(c*columns[b][1][j] for c,b in zip(x,basis))
            delta.append(value.numerator*pow(value.denominator,-1,PRIME)%PRIME)
        if not any(delta):continue
        if not chosen or (residues[0][0]*delta[1]-residues[0][1]*delta[0])%PRIME:
            chosen.append(col);residues.append(delta)
        if len(chosen)==2:break
    if len(chosen)!=2:raise AssertionError('no two scalar directions')
    matrix=[[columns[col][0].get(row,Fraction(0)) for col in basis]
            for row in pivot_rows]
    witnesses=[]
    for col in chosen:
        rhs=[columns[col][0].get(row,Fraction(0)) for row in pivot_rows]
        solution=central.solve_exact(matrix,rhs)
        residual=defaultdict(Fraction)
        for row,value in columns[col][0].items():residual[row]+=value
        for coefficient,base in zip(solution,basis):
            if coefficient:
                for row,value in columns[base][0].items():
                    residual[row]-=coefficient*value
        residual={row:value for row,value in residual.items() if value}
        if residual:raise AssertionError(('modular-only relation',col,len(residual)))
        normalized=central.normalized_coefficients(basis,col,solution)
        scalar=[sum(value*columns[source][1][j] for source,value in normalized)
                for j in range(2)]
        witnesses.append({'pivot_source':list(order[col]),
                          'coefficients':[[*order[source],value]
                                          for source,value in normalized],
                          'support':len(normalized),
                          'all_8200_selected_real_imag_rows_zero':True,
                          'scalar_coordinates':[[x.numerator,x.denominator]
                                                for x in scalar]})
    a,b=(Fraction(*x) for x in witnesses[0]['scalar_coordinates'])
    c,d=(Fraction(*x) for x in witnesses[1]['scalar_coordinates'])
    determinant=a*d-b*c
    if not determinant:raise AssertionError('dependent scalar')
    out=BASE/'theta8_leading_joint_j2_kernel.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-joint-j2-kernel-v1',
            'passed':True,'source_columns':len(columns),'modular_symbol_rank':len(basis),
            'witnesses':witnesses,
            'scalar_coordinate_determinant':[determinant.numerator,determinant.denominator],
            'exact_duplicate_source_matches':duplicates,
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in inputs},
            'boundary':'Exact syzygies on 4000 central and 100 j2 selected complex '
                       'rows only. j5/k6, outer cascade and off-sample full '
                       'P320 d0 remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'supports':[w['support'] for w in witnesses],
                      'scalar_determinant':report['scalar_coordinate_determinant']}))


if __name__=='__main__':main()
