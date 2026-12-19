#!/usr/bin/env python3
"""Rebuild the full scalar matrix from band receipts and certify a new minor."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
NORM = BASE / 'coupled_vector_320_scalar_row_normalization_k0_k5_v1.json'
ACTIVE = BASE / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'
FULL = BASE / 'coupled_vector_320_normalized_scalar_full_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_independent_modular_audit_v1.json'
PRIME = 65537
PHASE = pow(3, (PRIME-1)//4, PRIME)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mod(value):
    return value.numerator * pow(value.denominator, -1, PRIME) % PRIME


def add(matrix, row, col, value):
    matrix[row, col] = (int(matrix[row, col]) + mod(value)) % PRIME


def main():
    assert PHASE*PHASE % PRIME == PRIME-1
    index = json.loads(INDEX.read_text())
    norm = json.loads(NORM.read_text())
    active = json.loads(ACTIVE.read_text())
    full = json.loads(FULL.read_text())
    assert all(d['passed'] for d in (index,norm,active,full))
    scales = {x['source_column']:Fraction(
        x['primitive_to_unit_highest_numerator'],
        x['primitive_to_unit_highest_denominator'])
        for x in norm['primitive_source_scales_k0_k4']}
    assert len(scales)==64
    matrix = np.zeros((496,393),dtype=np.int64)
    for row,col,real,imag,den in active['entries']:
        add(matrix,row,col,Fraction(real+PHASE*imag,den))
    inputs = [INDEX,NORM,ACTIVE,FULL]
    low_bands = 0
    for mode in ('wedge','contraction'):
        degrees = range(5) if mode=='wedge' else range(1,5)
        for k in degrees:
            target_degree = k+(1 if mode=='wedge' else -1)
            path = BASE/f'coupled_vector_320_full_scalar_{mode}_k{k}_k{target_degree}_v1.json'
            data = json.loads(path.read_text())
            assert data['passed']
            inputs.append(path)
            source_start = index['by_radical_degree'][k]['source_column_start']
            target_start = index['by_radical_degree'][target_degree]['target_row_start']
            columns = data.get('source_column_coordinates_by_radical_type',
                               data.get('source_column_coordinates'))
            for j,channels in enumerate(columns):
                if isinstance(channels,list):
                    values=[Fraction(x,ch['denominator'])
                            for ch in channels for x in ch['numerator']]
                else:
                    values=[Fraction(x,channels['denominator'])
                            for x in channels['numerator']]
                assert len(values)==data['shape'][0]
                col=source_start+j
                for r,value in enumerate(values):
                    if value:add(matrix,target_start+r,col,value/scales[col])
            low_bands+=1
    assert low_bands==9
    high_bands=0
    for k in range(5,17):
        path=BASE/f'coupled_vector_320_factorized_scalar_k{k}_bands_v1.json'
        data=json.loads(path.read_text())
        assert data['passed'] and data['source_degree']==k
        inputs.append(path)
        source_start=index['by_radical_degree'][k]['source_column_start']
        for mode in ('wedge','contraction'):
            target_degree=k+(1 if mode=='wedge' else -1)
            columns=data[f'{mode}_columns_by_target_type']
            assert len(columns)==index['by_radical_degree'][k]['source_columns']
            target_rows=(index['by_radical_degree'][target_degree]['target_rows']
                         if target_degree<=16 else 0)
            assert data[f'{mode}_shape'][0]==target_rows
            if target_degree<=16:
                target_start=index['by_radical_degree'][target_degree]['target_row_start']
            for j,channels in enumerate(columns):
                values=[Fraction(x,ch['denominator'])
                        for ch in channels for x in ch['numerator']]
                assert len(values)==target_rows
                for r,value in enumerate(values):
                    if value:add(matrix,target_start+r,source_start+j,value)
            if target_degree<=16:high_bands+=1
    assert high_bands==23 and low_bands+high_bands==32
    replay=np.zeros_like(matrix)
    for row,col,degree,rn,rd,inn,ind in full['entries']:
        add(replay,row,col,Fraction(rn,rd)+PHASE*Fraction(inn,ind))
    assert np.array_equal(matrix,replay)
    changed=matrix.copy()
    changed[0,0]=(changed[0,0]+1)%PRIME
    assert not np.array_equal(changed,replay)
    # Column echelon, independent of the row-elimination code in the producer.
    pivot_rows=[]
    basis=[]
    for col in range(393):
        vector=matrix[:,col].copy()
        for pivot,prior in zip(pivot_rows,basis):
            if vector[pivot]:vector=(vector-vector[pivot]*prior)%PRIME
        nonzero=np.flatnonzero(vector)
        assert len(nonzero),col
        pivot=int(nonzero[0])
        vector=vector*pow(int(vector[pivot]),-1,PRIME)%PRIME
        pivot_rows.append(pivot)
        basis.append(vector)
    assert len(set(pivot_rows))==393
    minor=matrix[pivot_rows].copy()
    determinant=1
    for col in range(393):
        pivots=np.flatnonzero(minor[col:,col])
        assert len(pivots)
        row=col+int(pivots[0])
        if row!=col:
            minor[[col,row]]=minor[[row,col]]
            determinant=-determinant
        value=int(minor[col,col])
        determinant=determinant*value%PRIME
        if col+1<393:
            factors=minor[col+1:,col]*pow(value,-1,PRIME)%PRIME
            minor[col+1:,col:]=(
                minor[col+1:,col:]-factors[:,None]*minor[col,col:]
            )%PRIME
    assert determinant
    report={
        'schema':'coupled-vector-320-full-scalar-independent-modular-audit-v1',
        'passed':True,
        'prime':PRIME,
        'imaginary_unit_mod_prime':PHASE,
        's_value':1,
        'reconstructed_matrix_equal_on_all_cells':True,
        'matrix_shape':[496,393],
        'matrix_nonzero_cells':int(np.count_nonzero(matrix)),
        'low_bands':low_bands,
        'factorized_bands':high_bands,
        'column_rank':len(pivot_rows),
        'independent_pivot_rows':pivot_rows,
        'independent_minor_determinant_mod_prime':determinant,
        'one_cell_mutation_detected':True,
        'input_sha256':{str(p.relative_to(ROOT)):sha(p)
                        for p in (*inputs,Path(__file__))},
        'boundary':'Independent band-receipt assembly and column-echelon full-rank proof for the specified scalar matrix at s=1. This is not an off-shell or unrestricted irreducibility theorem.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),
                      'rank':len(pivot_rows),
                      'determinant':determinant}))


if __name__=='__main__':
    main()
