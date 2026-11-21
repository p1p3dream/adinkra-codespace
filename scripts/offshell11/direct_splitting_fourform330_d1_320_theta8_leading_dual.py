#!/usr/bin/env python3
"""Find compact exact selected-row expressions for the theta-eight scalar map."""
import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRIME=65521


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load():
    columns={};inputs=[]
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
            if any(x[1][0] for x in values):
                raise AssertionError('imaginary L')
            candidate=(source['rows'],[Fraction(*x[0]) for x in values])
            if key in columns:
                if columns[key]!=candidate:
                    raise AssertionError(('duplicate mismatch',key))
            else:
                columns[key]=candidate
        inputs.extend((symbol_path,payload_path,l_path))
    order=sorted(columns)
    if not order:raise AssertionError('no columns')
    return order,[columns[key] for key in order],inputs


def modular_pivots(vectors):
    pivots={};selected=[]
    for index,vector in enumerate(vectors):
        reduced=[x.numerator*pow(x.denominator,-1,PRIME)%PRIME
                 if isinstance(x,Fraction) else x%PRIME for x in vector]
        for pivot in sorted(pivots):
            coefficient=reduced[pivot]
            if coefficient:
                basis=pivots[pivot]
                for j in range(pivot,len(reduced)):
                    reduced[j]=(reduced[j]-coefficient*basis[j])%PRIME
        pivot=next((j for j,value in enumerate(reduced) if value),None)
        if pivot is None:continue
        inverse=pow(reduced[pivot],-1,PRIME)
        pivots[pivot]=[value*inverse%PRIME if j>=pivot else 0
                       for j,value in enumerate(reduced)]
        selected.append(index)
    return selected,sorted(pivots)


def solve(matrix,vector):
    n=len(vector)
    augmented=[[Fraction(x) for x in row]+[Fraction(value)]
               for row,value in zip(matrix,vector)]
    for col in range(n):
        pivot=next((r for r in range(col,n) if augmented[r][col]),None)
        if pivot is None:raise AssertionError('singular exact pivot')
        augmented[col],augmented[pivot]=augmented[pivot],augmented[col]
        scale=augmented[col][col]
        augmented[col]=[x/scale for x in augmented[col]]
        for row in range(n):
            if row==col:continue
            scale=augmented[row][col]
            if scale:
                augmented[row]=[a-scale*b for a,b in zip(augmented[row],augmented[col])]
    return [row[-1] for row in augmented]


def main():
    order,columns,inputs=load()
    n=len(columns)
    rows=defaultdict(dict)
    for col,(entries,_) in enumerate(columns):
        for row,real,imag in entries:
            if Fraction(*real):rows[row,0][col]=Fraction(*real)
            if Fraction(*imag):rows[row,1][col]=Fraction(*imag)
    available=sorted(rows)
    vectors=[[rows[row].get(col,Fraction(0)) for col in range(n)]
             for row in available]
    selected_positions,_=modular_pivots(vectors)
    selected_rows=[available[index] for index in selected_positions]
    selected_vectors=[vectors[index] for index in selected_positions]
    _,source_pivots=modular_pivots(selected_vectors)
    rank=len(selected_rows)
    if len(source_pivots)!=rank:
        raise AssertionError('pivot count')
    results=[]
    for coordinate in range(2):
        target=[values[coordinate] for _,values in columns]
        equations=[[selected_vectors[i][col] for i in range(rank)]
                   for col in source_pivots]
        rhs=[target[col] for col in source_pivots]
        weights=solve(equations,rhs)
        residuals=[sum(weights[i]*selected_vectors[i][col]
                       for i in range(rank))-target[col]
                   for col in range(n)]
        first_bad=next((i for i,x in enumerate(residuals) if x),None)
        results.append({
            'coordinate':coordinate,
            'agrees_on_all_tested_columns':first_bad is None,
            'first_bad_column':(None if first_bad is None else list(order[first_bad])),
            'first_bad_residual':(None if first_bad is None else
                                  [residuals[first_bad].numerator,
                                   residuals[first_bad].denominator]),
            'row_weights':[[row[0],row[1],weight.numerator,weight.denominator]
                           for row,weight in zip(selected_rows,weights) if weight],
        })
    out=BASE/f'theta8_leading_dual_candidate_n{n}.json'
    report={
        'schema':'direct-splitting-fourform330-320-theta8-leading-dual-candidate-v2',
        'passed':all(x['agrees_on_all_tested_columns'] for x in results),
        'source_columns':n,'selected_symbol_rank_mod_65521':rank,
        'selected_target_row_indices':[list(row) for row in selected_rows],
        'source_pivot_columns':[list(order[i]) for i in source_pivots],
        'coordinate_functionals':results,
        'column_labels':[list(x) for x in order],
        'bindings':{str(path.relative_to(ROOT)):sha(path)
                    for path in (BASE/'theta8_leading_selected_rows.json',*inputs)},
        'boundary':'Exact characteristic-zero row functionals on only the '
                   'tested source columns and 4000 complex selected target '
                   'coordinates, split into real/imaginary rows. '
                   'A full central-source no-go requires all180 channels, '
                   'then independent source replay; a selected-row survivor '
                   'still needs the complete d0 symbol.',
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'columns':n,'rank':rank,
                      'passed':report['passed'],
                      'weight_supports':[len(x['row_weights']) for x in results],
                      'first_bad':[x['first_bad_column'] for x in results]}))


if __name__=='__main__':main()
