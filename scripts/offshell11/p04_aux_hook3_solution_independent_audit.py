#!/usr/bin/env python3
"""Independent exact replay of the six-irrep bounded P04 witness."""

import hashlib
import json
from fractions import Fraction
from math import gcd
from pathlib import Path

from p04_aux_form_span_generic_independent_audit import rank

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results'
SOLUTION=BASE/'direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json'
OUT=BASE/'direct_splitting_p04_aux_mixed_h3_20261031/solution_independent_audit.json'
FROZEN=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
SOURCES=(
 ('form1',11,2,6,'direct_splitting_p04_aux_form1_composition_20261031/receipt.json'),
 ('form2',55,2,6,'direct_splitting_p04_aux55_composition_20261031/receipt.json'),
 ('form3',165,2,6,'direct_splitting_p04_aux165_composition_20261031/receipt.json'),
 ('hook1',65,1,24,'direct_splitting_p04_aux65_composition_20261031/receipt.json'),
 ('hook2',429,1,4,'direct_splitting_p04_aux_hook2_20261031/composition_receipt.json'),
 ('hook3',1430,1,4,'direct_splitting_p04_aux_hook3_20261031/composition_receipt.json'),
)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    receipt=json.loads(SOLUTION.read_text());assert receipt['passed']
    raw=json.loads(FROZEN.read_text())
    target=[Fraction(int(v),32) for group in raw['groups'] for v in group['frozen_numerator_coordinates']]
    assert len(target)==37
    gauge=[[Fraction(v) for group in raw['groups'] for v in group[key]]
           for key in ('gauge_left_coordinates','gauge_right_coordinates')]
    cols=list(gauge)
    bindings={str(FROZEN.relative_to(ROOT)):sha(FROZEN)}
    bounds=[]
    for name,dimension,nx,ny,rel in SOURCES:
        path=BASE/rel;d=json.loads(path.read_text())
        assert d['passed'] and d['candidate_compositions']==nx*ny
        assert d['source_hom_dimension']==nx and 0<d['return_hom_dimension']<=ny
        start=len(cols)
        for j in range(nx*ny):
            row=[Fraction(v) for group in d['groups'] for v in group['candidate_coordinates'][j]]
            assert len(row)==37
            cols.append(row)
        bounds.append((name,dimension,nx,ny,start,len(cols)))
        bindings[str(path.relative_to(ROOT))]=sha(path)
    assert bindings==receipt['input_sha256']
    assert len(cols)==len(receipt['integer_numerators'])
    denominator=receipt['common_denominator']
    coeff=[Fraction(n,denominator) for n in receipt['integer_numerators']]
    assert gcd(*[abs(n) for n in receipt['integer_numerators']])==1
    assert all(sum(c*row[i] for c,row in zip(coeff,cols))==target[i] for i in range(37))
    assert [str(coeff[0]),str(coeff[1])]==[
        receipt['gauge_coefficients']['gauge_left_coordinates'],
        receipt['gauge_coefficients']['gauge_right_coordinates']]
    assert rank(cols)==receipt['rank_of_candidate_plus_gauge_matrix']==37
    assert all(rank(cols,p)==37 for p in (65521,65519,65537))
    copies=0;rows=[]
    for item,(name,dimension,nx,ny,start,end) in zip(receipt['per_irrep'],bounds):
        matrix=[coeff[start+i*ny:start+(i+1)*ny] for i in range(nx)]
        matrix_saved=[[Fraction(v) for v in row] for row in item['coefficient_matrix']]
        assert item['irrep']==name and matrix==matrix_saved
        rk=rank(matrix)
        assert rk==item['matrix_rank_minimum_copies_for_this_solution']
        assert sum(v!=0 for row in matrix for v in row)==item['nonzero_product_terms']
        copies+=rk;rows.append([name,dimension,rk,item['nonzero_product_terms']])
    assert copies==receipt['total_copies_for_this_solution']==9
    size=sum(d*r for _,d,r,_ in rows)
    assert size==2386
    result={
      'schema':'p04-aux-hook3-solution-independent-audit-v1',
      'passed':True,
      'exact_cells_reconstructed':37,
      'candidate_plus_gauge_rank_Q':rank(cols),
      'candidate_plus_gauge_ranks_three_primes':{str(p):rank(cols,p) for p in (65521,65519,65537)},
      'common_denominator':denominator,
      'gauge_coefficients':[str(coeff[0]),str(coeff[1])],
      'per_irrep_copy_ranks':rows,
      'total_copy_rank':copies,
      'total_auxiliary_bosonic_dimension_for_this_solution':size,
      'input_sha256':bindings|{str(SOLUTION.relative_to(ROOT)):sha(SOLUTION)},
      'scope':'Independent exact 37-cell equality and per-irrep coefficient-matrix ranks for the bounded X0/Y1 frozen law. The nine copies are the minimum for this chosen coefficient decomposition, not a universal minimum. Typed Lorentz covariance and full32 closure remain separate.',
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
