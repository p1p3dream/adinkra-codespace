#!/usr/bin/env python3
"""Exact low-order scalar lift jets and modular DVR invariant factors."""

import collections
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
INDEX=BASE/'coupled_vector_320_full_scalar_band_index_v1.json'
FULL=BASE/'coupled_vector_320_normalized_scalar_full_v1.json'
KERNEL=BASE/'coupled_vector_320_scalar_s0_exact_kernel_v1.json'
OUT=BASE/'coupled_vector_320_scalar_dvr_valuation_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_scaled(dest,source,factor):
    for key,value in source.items():
        new=dest.get(key,F(0))+factor*value
        if new:dest[key]=new
        else:dest.pop(key,None)


def combine(vectors,coefficients):
    result={}
    for j,value in coefficients.items():
        add_scaled(result,vectors[j],value)
    return result


def apply(columns,source):
    return combine(columns,source)


def echelon(columns):
    pivots=[]
    basis={}
    relations=[]
    for col,original in enumerate(columns):
        vector=dict(original)
        representation={col:F(1)}
        for pivot in pivots:
            factor=vector.get(pivot,F(0))
            if factor:
                old_vector,old_rep=basis[pivot]
                add_scaled(vector,old_vector,-factor)
                add_scaled(representation,old_rep,-factor)
        if vector:
            pivot=min(vector)
            factor=vector[pivot]
            basis[pivot]=({j:value/factor for j,value in vector.items()},
                          {j:value/factor for j,value in representation.items()})
            pivots.append(pivot)
        else:
            assert representation
            assert not apply(columns,representation)
            relations.append(representation)
    return pivots,basis,relations


def reduce(vector,pivots,basis):
    remainder=dict(vector)
    source={}
    for pivot in pivots:
        factor=remainder.get(pivot,F(0))
        if factor:
            old_vector,old_source=basis[pivot]
            add_scaled(remainder,old_vector,-factor)
            add_scaled(source,old_source,factor)
    return remainder,source


def saved(vector):
    return [[j,value.numerator,value.denominator]
            for j,value in sorted(vector.items())]


def rank_mod(matrix,prime):
    work=matrix.copy()
    rank=0
    for col in range(work.shape[1]):
        candidates=np.flatnonzero(work[rank:,col])
        if not len(candidates):continue
        pivot=rank+int(candidates[0])
        work[[rank,pivot]]=work[[pivot,rank]]
        value=pow(int(work[rank,col]),-1,prime)
        if rank+1<work.shape[0]:
            factors=work[rank+1:,col]*value%prime
            work[rank+1:,col:]=(
                work[rank+1:,col:]-factors[:,None]*work[rank,col:]
            )%prime
        rank+=1
    return rank


def main():
    index=json.loads(INDEX.read_text())['by_radical_degree']
    full=json.loads(FULL.read_text())
    kernel=json.loads(KERNEL.read_text())
    assert full['passed'] and kernel['passed']
    assert kernel['exact_rational_rank']==387
    source_degree={j:k for k,block in enumerate(index)
                   for j in range(block['source_column_start'],
                                  block['source_column_start']+block['source_columns'])}
    target_degree={j:k for k,block in enumerate(index)
                   for j in range(block['target_row_start'],
                                  block['target_row_start']+block['target_rows'])}
    m0=[{} for _ in range(393)]
    m1=[{} for _ in range(393)]
    for row,col,degree,rn,rd,inn,ind in full['entries']:
        source_k,target_k=source_degree[col],target_degree[row]
        if degree==0 and source_k==target_k:
            assert rn==0
            value=F(inn,ind)
        elif degree==0 and target_k==source_k+1:
            assert inn==0
            value=-F(rn,rd)
        else:
            assert degree==1 and target_k==source_k-1 and inn==0
            value=F(rn,rd)
        if value:(m0 if degree==0 else m1)[col][row]=value
    pivots,basis,relations=echelon(m0)
    assert len(pivots)==387 and len(relations)==6
    assert [max(x) for x in relations]==[
        x['free_source_column'] for x in kernel['relations']]
    assert [saved(x) for x in relations]==[
        x['support'] for x in kernel['relations']]
    defects=[]
    preimages=[]
    for vector in relations:
        defect,preimage=reduce(apply(m1,vector),pivots,basis)
        defects.append(defect)
        preimages.append(preimage)
    e1_pivots,e1_basis,first_lifts=echelon(defects)
    assert len(e1_pivots)==4 and len(first_lifts)==2
    first_jets=[]
    for combination in first_lifts:
        x0=combine(relations,combination)
        x1=combine(preimages,{j:-v for j,v in combination.items()})
        residual=apply(m0,x1)
        add_scaled(residual,apply(m1,x0),F(1))
        assert not residual
        first_jets.append((x0,x1))
    second_defects=[]
    for x0,x1 in first_jets:
        defect,_=reduce(apply(m1,x1),pivots,basis)
        quotient,_=reduce(defect,e1_pivots,e1_basis)
        second_defects.append(quotient)
    e2_pivots,e2_basis,second_lifts=echelon(second_defects)
    assert len(e2_pivots)==1 and len(second_lifts)==1
    combination=second_lifts[0]
    x0=combine([x[0] for x in first_jets],combination)
    x1=combine([x[1] for x in first_jets],combination)
    residual,_=reduce(apply(m1,x1),pivots,basis)
    remainder,e1_coefficients=reduce(residual,e1_pivots,e1_basis)
    assert not remainder
    add_scaled(x1,combine(relations,{j:-v for j,v in e1_coefficients.items()}),F(1))
    second_residual,second_preimage=reduce(apply(m1,x1),pivots,basis)
    assert not second_residual
    x2={j:-value for j,value in second_preimage.items()}
    assert not apply(m0,x0)
    check=apply(m0,x1);add_scaled(check,apply(m1,x0),F(1));assert not check
    check=apply(m0,x2);add_scaled(check,apply(m1,x1),F(1));assert not check
    prime=65537
    phase=pow(3,(prime-1)//4,prime)
    assert phase*phase%prime==prime-1
    blocks=[np.zeros((496,393),dtype=np.int64) for _ in range(2)]
    for row,col,degree,rn,rd,inn,ind in full['entries']:
        value=(rn*pow(rd,-1,prime)+phase*inn*pow(ind,-1,prime))%prime
        blocks[degree][row,col]=(blocks[degree][row,col]+value)%prime
    jets=[]
    for order in range(1,5):
        matrix=np.zeros((496*order,393*order),dtype=np.int64)
        for j in range(order):
            matrix[496*j:496*(j+1),393*j:393*(j+1)]=blocks[0]
            if j:
                matrix[496*j:496*(j+1),393*(j-1):393*j]=blocks[1]
        rank=rank_mod(matrix,prime)
        nullity=393*order-rank
        jets.append({'order':order,'shape':[496*order,393*order],
                     'rank_mod_prime':rank,'nullity_mod_prime':nullity})
        print(f'jet order {order} modular nullity {nullity}',flush=True)
    assert [x['nullity_mod_prime'] for x in jets]==[6,8,9,9]
    # Exact first/second lifts give the matching characteristic-zero lower bounds.
    # The modular jet nullities give upper bounds, so the Smith valuations are fixed.
    report={
        'schema':'coupled-vector-320-scalar-dvr-valuation-v1',
        'passed':True,
        'exact_special_fibre_rank':387,
        'exact_special_fibre_nullity':6,
        'first_obstruction_rank_exact':4,
        'independent_exact_first_lifts':2,
        'second_obstruction_quotient_rank_exact':1,
        'independent_exact_second_lifts':1,
        'first_lift_jets':[{'x0':saved(x0),'x1':saved(x1)}
                           for x0,x1 in first_jets],
        'second_lift_jet':{'x0':saved(x0),'x1':saved(x1),'x2':saved(x2)},
        'modular_jet_checks':jets,
        'positive_smith_valuations':[1,1,1,1,2,3],
        'positive_valuation_sum':9,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                        for p in (INDEX,FULL,KERNEL,Path(__file__))},
        'boundary':'Exact scalar DVR invariant factors for the specified 496x393 matrix. Its regular kernel is zero; these valuations describe special-fibre torsion, not an off-shell parent or unrestricted irreducibility.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'smith_valuations':report['positive_smith_valuations']}))


if __name__=='__main__':
    main()
