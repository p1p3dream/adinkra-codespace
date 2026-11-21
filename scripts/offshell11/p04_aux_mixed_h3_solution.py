#!/usr/bin/env python3
"""Exact six-irrep degree-(0,1) P04 auxiliary composition witness."""
from __future__ import annotations
import hashlib,json
from fractions import Fraction
from functools import reduce
from math import gcd,lcm
from pathlib import Path
from verify_p04_first_slice_rank import rref
from p04_aux330_composition_screen import solve_many
ROOT=Path(__file__).resolve().parents[2]
FROZEN=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/solution_receipt.json'
FILES=[('form1','results/direct_splitting_p04_aux_form1_composition_20261031/receipt.json',2,6),
       ('form2','results/direct_splitting_p04_aux55_composition_20261031/receipt.json',2,6),
       ('form3','results/direct_splitting_p04_aux165_composition_20261031/receipt.json',2,6),
       ('hook1','results/direct_splitting_p04_aux65_composition_20261031/receipt.json',1,24),
       ('hook2','results/direct_splitting_p04_aux_hook2_20261031/composition_receipt.json',1,4),
       ('hook3','results/direct_splitting_p04_aux_hook3_20261031/composition_receipt.json',1,4)]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(A):return len(rref(A,len(A[0]))[1]) if A and A[0] else 0

def main():
    raw=json.loads(FROZEN.read_text())
    frozen=[Fraction(int(x),32) for g in raw['groups'] for x in g['frozen_numerator_coordinates']]
    gauge=[([Fraction(x) for g in raw['groups'] for x in g[field]],field)
           for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    cols=[v for v,n in gauge];names=[n for v,n in gauge];sha_map={str(FROZEN.relative_to(ROOT)):sha(FROZEN)}
    bounds=[]
    for name,rel,xnum,ynum in FILES:
        p=ROOT/rel;d=json.loads(p.read_text());sha_map[rel]=sha(p)
        assert d['candidate_compositions']==xnum*ynum
        start=len(cols)
        for j in range(xnum*ynum):
            cols.append([Fraction(x) for group in d['groups'] for x in group['candidate_coordinates'][j]])
            names.append((name,j//ynum,j%ynum))
        bounds.append((name,start,len(cols),xnum,ynum))
    assert all(len(v)==37 for v in cols)
    matrix=[[v[i] for v in cols] for i in range(37)]
    _,pivots=rref(matrix,len(cols))
    assert len(pivots)==37
    square=[[matrix[i][j] for j in pivots] for i in range(37)]
    z=[row[0] for row in solve_many(square,[[x] for x in frozen])]
    coeff=[Fraction(0)]*len(cols)
    for j,v in zip(pivots,z):coeff[j]=v
    assert all(sum(coeff[j]*cols[j][i] for j in range(len(cols)))==frozen[i] for i in range(37))
    per_irrep=[]
    for name,start,end,xnum,ynum in bounds:
        A=[coeff[start+i*ynum:start+(i+1)*ynum] for i in range(xnum)]
        per_irrep.append({'irrep':name,'X_hom':xnum,'Y_displayed_orders':ynum,
                          'coefficient_matrix':[[str(x) for x in row] for row in A],
                          'matrix_rank_minimum_copies_for_this_solution':rank(A),
                          'nonzero_product_terms':sum(bool(x) for row in A for x in row)})
    den=reduce(lcm,(x.denominator for x in coeff),1)
    nums=[int(x*den) for x in coeff]
    assert all(sum(nums[j]*cols[j][i] for j in range(len(cols)))==den*frozen[i] for i in range(37))
    # Last-coordinate mutation of frozen cannot be reconstructed by sealed witness.
    mutated=list(frozen);mutated[0]+=1
    assert sum(coeff[j]*cols[j][0] for j in range(len(cols)))!=mutated[0]
    receipt={'passed':True,'scope':'Exact 37-coordinate frozen P04 class as six-irrep X0/Y1 composition sum plus two gauge lifts; full closure and component dynamics not established.',
             'input_sha256':sha_map,'rank_of_candidate_plus_gauge_matrix':rank(matrix),
             'selected_independent_columns':pivots,'gauge_coefficients':{names[i]:str(coeff[i]) for i in range(2)},
             'per_irrep':per_irrep,'total_copies_for_this_solution':sum(x['matrix_rank_minimum_copies_for_this_solution'] for x in per_irrep),
             'common_denominator':den,'integer_numerators':nums,'exact_reconstruction_cells':37,
             'one_cell_mutation_detected':True}
    OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print('rank',receipt['rank_of_candidate_plus_gauge_matrix'],'copies',receipt['total_copies_for_this_solution'],'gauge',receipt['gauge_coefficients'])
    print([(x['irrep'],x['matrix_rank_minimum_copies_for_this_solution'],x['nonzero_product_terms']) for x in per_irrep])
if __name__=='__main__':main()
