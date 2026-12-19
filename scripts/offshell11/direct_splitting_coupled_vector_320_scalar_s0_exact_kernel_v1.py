#!/usr/bin/env python3
"""Exact rational special-fibre scalar rank and kernel after degree rephasing."""

import collections
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
INDEX=BASE/'coupled_vector_320_full_scalar_band_index_v1.json'
FULL=BASE/'coupled_vector_320_normalized_scalar_full_v1.json'
OUT=BASE/'coupled_vector_320_scalar_s0_exact_kernel_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def subtract_scaled(vector,basis,factor):
    for key,value in basis.items():
        new=vector.get(key,Fraction(0))-factor*value
        if new:vector[key]=new
        else:vector.pop(key,None)


def main():
    index=json.loads(INDEX.read_text())['by_radical_degree']
    full=json.loads(FULL.read_text())
    assert full['passed'] and full['shape']==[496,393]
    assert all(x['rank']==387 for x in full['modular_evaluation_checks']
               if x['s_value']==0)
    source_degree={j:k for k,block in enumerate(index)
                   for j in range(block['source_column_start'],
                                  block['source_column_start']+block['source_columns'])}
    target_degree={j:k for k,block in enumerate(index)
                   for j in range(block['target_row_start'],
                                  block['target_row_start']+block['target_rows'])}
    assert len(source_degree)==393 and len(target_degree)==496
    columns=[{} for _ in range(393)]
    original_entries=[]
    for row,col,degree,rn,rd,inn,ind in full['entries']:
        if degree:continue
        original_entries.append((row,col,Fraction(rn,rd),Fraction(inn,ind)))
        source_k,target_k=source_degree[col],target_degree[row]
        if target_k==source_k:
            assert rn==0
            value=Fraction(inn,ind)
        else:
            assert target_k==source_k+1 and inn==0
            value=-Fraction(rn,rd)
        if value:
            assert row not in columns[col]
            columns[col][row]=value
    pivots=[]
    basis={}
    relations=[]
    for col,original in enumerate(columns):
        vector=dict(original)
        representation={col:Fraction(1)}
        for pivot in pivots:
            factor=vector.get(pivot,Fraction(0))
            if factor:
                old_vector,old_rep=basis[pivot]
                subtract_scaled(vector,old_vector,factor)
                subtract_scaled(representation,old_rep,factor)
        if vector:
            pivot=min(vector)
            factor=vector[pivot]
            inverse=1/factor
            basis[pivot]=({j:value*inverse for j,value in vector.items()},
                          {j:value*inverse for j,value in representation.items()})
            pivots.append(pivot)
        else:
            assert representation
            residual=collections.defaultdict(Fraction)
            for j,coefficient in representation.items():
                for row,value in columns[j].items():
                    residual[row]+=coefficient*value
            assert not any(residual.values())
            original_support={}
            for j,value in representation.items():
                power=source_degree[j]%4
                original_support[j]=(
                    value if power==0 else -value if power==2 else Fraction(0),
                    value if power==1 else -value if power==3 else Fraction(0))
            original_real=collections.defaultdict(Fraction)
            original_imag=collections.defaultdict(Fraction)
            for row,j,a,b in original_entries:
                if j in original_support:
                    x,y=original_support[j]
                    original_real[row]+=a*x-b*y
                    original_imag[row]+=a*y+b*x
            assert not any(original_real.values())
            assert not any(original_imag.values())
            relations.append({'free_source_column':col,
                              'support':[[j,value.numerator,value.denominator]
                                         for j,value in sorted(representation.items())],
                              'original_gaussian_support':[
                                  [j,x.numerator,x.denominator,
                                   y.numerator,y.denominator]
                                  for j,(x,y) in sorted(original_support.items())],
                              'support_count':len(representation)})
        if (col+1)%25==0 or col==392:
            print(f'columns {col+1}/393 rank {len(pivots)} nullity {len(relations)}',flush=True)
    assert len(pivots)+len(relations)==393
    assert len({x['free_source_column'] for x in relations})==len(relations)
    report={
        'schema':'coupled-vector-320-scalar-s0-exact-kernel-v1',
        'passed':True,
        'exact_rational_rank':len(pivots),
        'exact_rational_nullity':len(relations),
        'rephasing_rule':'Multiply target radical degree k by i^(-k-1) and source radical degree k by i^k. Active imaginary entries become positive real and wedge real entries acquire a minus sign.',
        'pivot_target_rows':pivots,
        'relations':relations,
        'all_relations_checked_on_full_496_row_matrix':True,
        'all_original_gaussian_relations_checked_on_full_496_row_matrix':True,
        'two_prime_modular_lower_bound_rank':387,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                        for p in (INDEX,FULL,Path(__file__))},
        'boundary':'Exact s=0 special-fibre scalar rank and kernel. No nonzero regular scalar lift exists because the full polynomial matrix has generic rank 393. This is not an off-shell irreducibility theorem.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'rank':len(pivots),'nullity':len(relations),
                      'relation_supports':[x['support_count'] for x in relations]}))


if __name__=='__main__':
    main()
