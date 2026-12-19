#!/usr/bin/env python3
"""Extract exact scalar-positive vectors from the selected theta-eight symbol."""
import gzip
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load():
    columns={};inputs=[];duplicates=0
    for symbol_path in sorted(BASE.glob('theta8_*selected_symbol_k*.json')):
        symbol=json.loads(symbol_path.read_text())
        if not symbol.get('passed') or symbol.get('selected_rows')!=4000:
            continue
        l_path=BASE/(symbol_path.stem.replace('selected_symbol','l_probe')+'.json')
        if not l_path.exists():continue
        l=json.loads(l_path.read_text())
        payload_path=ROOT/symbol['payload']
        if sha(payload_path)!=symbol['payload_sha256']:
            raise AssertionError('payload hash')
        with gzip.open(payload_path,'rt') as handle:
            payload=json.load(handle)['columns']
        if len(payload)!=len(l['coordinate_values']):
            raise AssertionError('L alignment')
        for index,(source,values) in enumerate(zip(payload,l['coordinate_values'])):
            key=(source['k'],source['branch'],source['copy'])
            if 'column_labels' in l and l['column_labels'][index]!=[source['branch'],source['copy']]:
                raise AssertionError('branch alignment')
            if any(value[1][0] for value in values):
                raise AssertionError('imaginary L coordinate')
            rows={}
            for row,real,imag in source['rows']:
                if real[0]:rows[2*row]=Fraction(*real)
                if imag[0]:rows[2*row+1]=Fraction(*imag)
            candidate=(rows,tuple(Fraction(*value[0]) for value in values))
            if key in columns:
                if columns[key]!=candidate:
                    raise AssertionError(('duplicate mismatch',key))
                duplicates+=1
            else:columns[key]=candidate
        inputs.extend((symbol_path,payload_path,l_path))
    order=sorted(columns)
    return order,[columns[key] for key in order],inputs,duplicates


def modular_basis(columns):
    pivots={};basis=[]
    for col,(sparse,_) in enumerate(columns):
        vector=[0]*8000
        for row,value in sparse.items():
            vector[row]=value.numerator*pow(value.denominator,-1,PRIME)%PRIME
        for pivot in sorted(pivots):
            scale=vector[pivot]
            if scale:
                base=pivots[pivot]
                for j in range(pivot,8000):
                    vector[j]=(vector[j]-scale*base[j])%PRIME
        pivot=next((j for j,x in enumerate(vector) if x),None)
        if pivot is None:continue
        inverse=pow(vector[pivot],-1,PRIME)
        pivots[pivot]=[x*inverse%PRIME if j>=pivot else 0
                       for j,x in enumerate(vector)]
        basis.append(col)
    return basis,sorted(pivots)


def solve_mod(matrix,rhs):
    n=len(rhs)
    aug=[list(row)+[rhs[i]] for i,row in enumerate(matrix)]
    for col in range(n):
        pivot=next((r for r in range(col,n) if aug[r][col]%PRIME),None)
        if pivot is None:raise AssertionError('modular singular minor')
        aug[col],aug[pivot]=aug[pivot],aug[col]
        inverse=pow(aug[col][col],-1,PRIME)
        aug[col]=[x*inverse%PRIME for x in aug[col]]
        for row in range(n):
            if row==col:continue
            scale=aug[row][col]
            if scale:
                aug[row]=[(a-scale*b)%PRIME
                          for a,b in zip(aug[row],aug[col])]
    return [row[-1] for row in aug]


def solve_exact(matrix,rhs):
    n=len(rhs)
    aug=[[Fraction(x) for x in row]+[Fraction(rhs[i])]
         for i,row in enumerate(matrix)]
    for col in range(n):
        pivot=next((r for r in range(col,n) if aug[r][col]),None)
        if pivot is None:raise AssertionError('exact singular minor')
        aug[col],aug[pivot]=aug[pivot],aug[col]
        inverse=1/aug[col][col]
        aug[col]=[x*inverse for x in aug[col]]
        for row in range(n):
            if row==col:continue
            scale=aug[row][col]
            if scale:
                aug[row]=[a-scale*b for a,b in zip(aug[row],aug[col])]
    return [row[-1] for row in aug]


def normalized_coefficients(basis,candidate,solution):
    pairs=[(candidate,Fraction(1))]+[(col,-value)
                                     for col,value in zip(basis,solution) if value]
    denominator=math.lcm(*(value.denominator for _,value in pairs))
    integers=[(col,int(value*denominator)) for col,value in pairs]
    gcd=math.gcd(*(abs(value) for _,value in integers))
    return [(col,value//gcd) for col,value in integers]


def main():
    order,columns,inputs,duplicates=load()
    basis,pivot_rows=modular_basis(columns)
    rank=len(basis)
    matrix_mod=[[columns[col][0].get(row,Fraction(0)).numerator*
                 pow(columns[col][0].get(row,Fraction(0)).denominator,-1,PRIME)%PRIME
                 for col in basis] for row in pivot_rows]
    chosen=[];candidate_residues=[]
    for col,(sparse,L) in enumerate(columns):
        if col in basis:continue
        rhs=[sparse.get(row,Fraction(0)) for row in pivot_rows]
        x=solve_mod(matrix_mod,[value.numerator*
                                pow(value.denominator,-1,PRIME)%PRIME
                                for value in rhs])
        residue=[(L[j]-sum(xi*columns[base][1][j]
                           for xi,base in zip(x,basis)))%PRIME
                 for j in range(2)]
        residue=[value.numerator*pow(value.denominator,-1,PRIME)%PRIME
                 for value in residue]
        if not any(residue):continue
        if not chosen or (chosen and (candidate_residues[0][0]*residue[1]-
                                     candidate_residues[0][1]*residue[0])%PRIME):
            chosen.append(col);candidate_residues.append(residue)
        if len(chosen)==2:break
    if len(chosen)!=2:
        raise AssertionError(('no two modular scalar vectors',len(chosen),rank))
    matrix=[[columns[col][0].get(row,Fraction(0)) for col in basis]
            for row in pivot_rows]
    witnesses=[]
    for col in chosen:
        rhs=[columns[col][0].get(row,Fraction(0)) for row in pivot_rows]
        solution=solve_exact(matrix,rhs)
        sparse=defaultdict(Fraction)
        for row,value in columns[col][0].items():sparse[row]+=value
        for coefficient,base in zip(solution,basis):
            if coefficient:
                for row,value in columns[base][0].items():
                    sparse[row]-=coefficient*value
        residual={row:value for row,value in sparse.items() if value}
        if residual:
            raise AssertionError(('modular-only dependence',col,len(residual),
                                  next(iter(residual.items()))))
        normalized=normalized_coefficients(basis,col,solution)
        scalar=[sum(value*columns[source][1][j]
                    for source,value in normalized) for j in range(2)]
        witnesses.append({'pivot_source':list(order[col]),
                          'coefficients':[[*order[source],value]
                                          for source,value in normalized],
                          'support':len(normalized),
                          'all_8000_selected_real_imag_rows_zero':True,
                          'scalar_coordinates':[[x.numerator,x.denominator]
                                                for x in scalar]})
    a,b=(Fraction(*x) for x in witnesses[0]['scalar_coordinates'])
    c,d=(Fraction(*x) for x in witnesses[1]['scalar_coordinates'])
    determinant=a*d-b*c
    if not determinant:
        raise AssertionError('scalar witnesses dependent')
    out=BASE/f'theta8_leading_selected_kernel_n{len(columns)}.json'
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-selected-kernel-v1',
        'passed':True,'source_columns':len(columns),
        'selected_symbol_rank_mod_65521':rank,
        'independent_basis_columns':[list(order[i]) for i in basis],
        'pivot_row_indices':pivot_rows,
        'exact_scalar_positive_selected_kernel_witnesses':witnesses,
        'scalar_coordinate_determinant':[determinant.numerator,
                                         determinant.denominator],
        'exact_duplicate_source_matches':duplicates,
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (BASE/'theta8_leading_selected_rows.json',*inputs)},
        'boundary':'Two exact scalar-positive relations on all 4000 selected '
                   'complex central target coordinates. The rank is modular '
                   'only; the relations are exact on selected rows. Full '
                   'P320 d0, outer radical target rows and momentum lift '
                   'remain open.',
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'source_columns':len(columns),
                      'rank':rank,'supports':[x['support'] for x in witnesses],
                      'scalar_determinant':report['scalar_coordinate_determinant']}))


if __name__=='__main__':main()
