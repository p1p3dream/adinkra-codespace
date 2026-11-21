#!/usr/bin/env python3
"""Exact coupled theta10 correction screen on all j3/j4/j5 invariant targets."""
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta9_target_all372_binder.json'
PRE=BASE/'theta10_lift_preflight.json'
SECTORS=((3,'128'),(3,'16'),(4,'128'),(4,'16'),(5,'128'),(5,'16'))
BLOCKS=tuple((k,branch) for k in (3,4,5,6)
             for branch in ('126','84p','84n','36'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def add_scaled(out,old,scale):
    for key,value in old.items():
        next_value=out.get(key,0)-scale*value
        if next_value:out[key]=next_value
        else:out.pop(key,None)


def echelon(columns,defect):
    pivots={};independent=[]
    for index,column in enumerate(columns):
        row={i:value for i,value in enumerate(column) if value}
        expression={index:Fraction(1)}
        while row:
            lead=min(row)
            old=pivots.get(lead)
            if old is None:
                scale=row[lead]
                pivots[lead]=({i:value/scale for i,value in row.items()},
                              {i:value/scale for i,value in expression.items()})
                independent.append(index)
                break
            scale=row[lead]
            add_scaled(row,old[0],scale)
            add_scaled(expression,old[1],scale)
    residual={i:value for i,value in enumerate(defect) if value}
    expression={}
    while residual:
        lead=min(residual)
        old=pivots.get(lead)
        if old is None:break
        scale=residual[lead]
        add_scaled(residual,old[0],scale)
        add_scaled(expression,old[1],scale)
    if residual:
        first=min(residual)
        left={first:Fraction(1)}
        for pivot in sorted((p for p in pivots if p<first),reverse=True):
            vector=pivots[pivot][0]
            coefficient=-sum(value*vector.get(row,0)
                             for row,value in left.items() if row>pivot)
            if coefficient:left[pivot]=coefficient
        if any(sum(value*column[row] for row,value in left.items())
               for column in columns):
            raise AssertionError('exact left separator on source columns')
        if sum(value*defect[row] for row,value in left.items())!=residual[first]:
            raise AssertionError('exact left separator on defect')
        return (len(pivots),len(pivots)+1,independent,None,
                {'first_residual_row':first,
                 'first_residual_value':residual[first],
                 'left_separator':left})
    solution={i:-value for i,value in expression.items() if value}
    if any(defect[row]!=sum(value*columns[i][row] for i,value in solution.items())
           for row in range(len(defect))):
        raise AssertionError('exact coupled membership solution')
    return len(pivots),len(pivots),independent,solution,None


def target_path(j,label):
    return (BASE/'theta9_pair_j3_128.json' if (j,label)==(3,'128')
            else BASE/f'theta9_pair_j{j}_{label}_sector_v2.json')


def main():
    binder=json.loads(TARGET.read_text());pre=json.loads(PRE.read_text())
    if not (binder['passed'] and pre['passed']):raise AssertionError('preflight receipts')
    bindings={str(path.relative_to(ROOT)):sha(path) for path in (TARGET,PRE)}
    target={}
    sector_slices={};offset=0
    for j,label in SECTORS:
        path=target_path(j,label)
        data=json.loads(path.read_text())
        if not data['passed']:raise AssertionError('target sector')
        target[j,label]=data
        bindings[str(path.relative_to(ROOT))]=sha(path)
        width=data['paired_invariant_target_dimension']*2
        sector_slices[j,label]=[offset,offset+width]
        offset+=width
    if offset!=744:raise AssertionError('target real/imag dimension')
    defect=[Fraction(value) for j,label in SECTORS
            for pair in target[j,label]['projected_momentum_values']
            for value in pair]
    columns=[];labels=[];nonzero=[]
    for k,branch in BLOCKS:
        external='84' if branch.startswith('84') else branch
        expected=pre['theta10_source_by_radical_degree'][k][external]
        sector_data={};source_references=set()
        for j,label in SECTORS:
            if j not in (k-1,k):continue
            path=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{label}.json'
            data=json.loads(path.read_text())
            if not data['passed'] or data['copies']!=list(range(expected)):
                raise AssertionError(('source sector completeness',k,branch,j,label))
            if data['bindings'][str(target_path(j,label).relative_to(ROOT))]!=bindings[str(target_path(j,label).relative_to(ROOT))]:
                raise AssertionError('target binding drift')
            bindings[str(path.relative_to(ROOT))]=sha(path)
            source_references.update((name,digest) for name,digest in data['bindings'].items()
                                     if 'theta10_source_highest_' in name)
            sector_data[j,label]=data
        if len(source_references)!=1:
            raise AssertionError(('mixed highest-source ABI',k,branch,source_references))
        for copy in range(expected):
            column=[]
            for j,label in SECTORS:
                if (j,label) in sector_data:
                    column.extend(Fraction(*number)
                                  for pair in sector_data[j,label]['projected_d0_values_rational_pairs'][copy]
                                  for number in pair)
                else:
                    column.extend([Fraction(0)]*(sector_slices[j,label][1]-sector_slices[j,label][0]))
            if len(column)!=744:raise AssertionError('source column width')
            columns.append(column);labels.append([k,branch,copy])
            nonzero.append(sum(bool(x) for x in column))
    if len(columns)!=444:raise AssertionError('source character completeness')
    if any(defect[row] for row in range(1,744,2)) or any(
            column[row] for column in columns for row in range(1,744,2)):
        raise AssertionError('real-form ABI; complex coefficients need separate reduction')
    rank,augmented,independent,solution,residual=echelon(columns,defect)
    matrix=BASE/'theta10_coupled_necessary_matrix.json.gz'
    payload={'schema':'direct-splitting-fourform330-theta10-coupled-necessary-matrix-v1',
             'source_labels':labels,'sector_real_imag_slices':{
                 f'j{j}_{label}':sector_slices[j,label] for j,label in SECTORS},
             'columns':[[[row,value.numerator,value.denominator]
                         for row,value in enumerate(column) if value]
                        for column in columns],
             'defect':[[value.numerator,value.denominator] for value in defect]}
    encoded=json.dumps(payload,separators=(',',':')).encode()
    with matrix.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as zipped:
            zipped.write(encoded)
    report={'schema':'direct-splitting-fourform330-theta10-coupled-necessary-rank-v1',
            'passed':True,'source_channels':444,'target_singlets':372,
            'real_imag_rows':744,'source_rank':rank,'defect_augmented_rank':augmented,
            'coefficient_field':'Q real-form entries; complex membership equivalent',
            'independent_source_labels':[labels[i] for i in independent],
            'source_nonzero_real_imag_rows':nonzero,
            'exact_membership_solution':([
                {'source':labels[i],'coefficient':[value.numerator,value.denominator]}
                for i,value in sorted(solution.items())] if solution is not None else None),
            'first_nonmembership_residual':(
                {'row':residual['first_residual_row'],
                 'value':[residual['first_residual_value'].numerator,
                          residual['first_residual_value'].denominator],
                 'left_separator':[
                     [row,value.numerator,value.denominator]
                     for row,value in sorted(residual['left_separator'].items())]}
                if residual else None),
            'matrix_payload':str(matrix.relative_to(ROOT)),
            'matrix_payload_sha256':sha(matrix),
            'bindings':bindings,
            'boundary':'Complete coupled j3/j4/j5 invariant-target necessary screen using '
                       'all444 k3..6 source channels. Off-support j2/j6 spill, k2/k7 '
                       'corrections, full theta-nine equality and higher momentum lift '
                       'remain separate even if this rank test passes.'}
    out=BASE/'theta10_coupled_necessary_rank.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'rank':rank,'augmented_rank':augmented,
                      'solution_terms':len(solution) if solution is not None else None,
                      'matrix_nonzero_entries':sum(nonzero)}),flush=True)


if __name__=='__main__':main()
