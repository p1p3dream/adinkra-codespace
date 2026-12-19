#!/usr/bin/env python3
"""Exact mixed-irrep P04 37-coordinate span and left separator."""
from __future__ import annotations
import hashlib,json
from fractions import Fraction
from functools import reduce
from math import gcd,lcm
from pathlib import Path
from verify_p04_first_slice_rank import rref
ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_span_20261031/receipt.json'
SCREENS=[('form0','results/direct_splitting_p04_aux_form0_composition_20261031/receipt.json'),
 ('form1','results/direct_splitting_p04_aux_form1_composition_20261031/receipt.json'),
 ('form2','results/direct_splitting_p04_aux55_composition_20261031/receipt.json'),
 ('form3','results/direct_splitting_p04_aux165_composition_20261031/receipt.json'),
 ('form4','results/direct_splitting_p04_aux330_composition_20261031/receipt.json'),
 ('form5','results/direct_splitting_p04_aux_form5_composition_20261031/receipt.json'),
 ('hook1','results/direct_splitting_p04_aux65_composition_20261031/receipt.json'),
 ('hook2','results/direct_splitting_p04_aux_hook2_20261031/composition_receipt.json')]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(cols):return len(rref(cols,37)[1]) if cols else 0

def main():
    data=json.loads(SOURCE.read_text())
    frozen=[Fraction(int(x),32) for g in data['groups'] for x in g['frozen_numerator_coordinates']]
    gl=[Fraction(x) for g in data['groups'] for x in g['gauge_left_coordinates']]
    gr=[Fraction(x) for g in data['groups'] for x in g['gauge_right_coordinates']]
    assert len(frozen)==len(gl)==len(gr)==37
    cols=[gl,gr];steps=[]
    for name,rel in SCREENS:
        p=ROOT/rel;d=json.loads(p.read_text());before=rank(cols)
        candidates=[[Fraction(x) for group in d['groups'] for x in group['candidate_coordinates'][j]]
                    for j in range(d['candidate_compositions'])]
        assert all(len(v)==37 for v in candidates)
        cols.extend(candidates)
        steps.append({'irrep':name,'candidate_count':len(candidates),
                      'raw_rank_before':before,'raw_rank_after':rank(cols),
                      'receipt_sha256':sha(p)})
    raw_rank=rank(cols);assert raw_rank==36
    full_rank=rank(cols+[frozen]);assert full_rank==37
    rows,pivots=rref(cols,37);free=[i for i in range(37) if i not in pivots]
    assert len(free)==1
    separator=[Fraction(0) for _ in range(37)];separator[free[0]]=1
    for row,pivot in enumerate(pivots):separator[pivot]=-rows[row][free[0]]
    den=reduce(lcm,(x.denominator for x in separator),1)
    integral=[int(x*den) for x in separator]
    content=reduce(gcd,(abs(x) for x in integral),0)
    integral=[x//content for x in integral]
    if next(x for x in integral if x)<0:integral=[-x for x in integral]
    assert all(sum(a*b for a,b in zip(integral,col))==0 for col in cols)
    witness=sum(a*b for a,b in zip(integral,frozen));assert witness!=0
    # A one-coordinate frozen mutation must be detected by the exact separator.
    pivot=next(i for i,a in enumerate(integral) if a)
    mutated=list(frozen);mutated[pivot]+=1
    assert sum(a*b for a,b in zip(integral,mutated))==witness+integral[pivot]
    receipt={'passed':True,'scope':'Mixed direct linear span of listed irreps, two archived gauge lifts and frozen P04 37-coordinate class. Per-irrep covariance is a separate gate.',
             'source_sha256':sha(SOURCE),'steps':steps,'raw_candidate_plus_gauge_rank':raw_rank,
             'rank_after_frozen':full_rank,'primitive_left_separator':integral,
             'separator_on_frozen':str(witness),'mutation_index':pivot,'mutation_separator_delta':integral[pivot],
             'frozen_in_span':False}
    OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(raw_rank,full_rank,witness)
if __name__=='__main__':main()
