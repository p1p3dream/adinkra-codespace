#!/usr/bin/env python3
"""Exact minimal irrep-type subsets in the bounded P04 37-coordinate span."""
from __future__ import annotations
import hashlib,json
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from verify_p04_first_slice_rank import rref
ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_subset_search.json'
FILES=[('form0','results/direct_splitting_p04_aux_form0_composition_20261031/receipt.json'),
 ('form1','results/direct_splitting_p04_aux_form1_composition_20261031/receipt.json'),
 ('form2','results/direct_splitting_p04_aux55_composition_20261031/receipt.json'),
 ('form3','results/direct_splitting_p04_aux165_composition_20261031/receipt.json'),
 ('form4','results/direct_splitting_p04_aux330_composition_20261031/receipt.json'),
 ('form5','results/direct_splitting_p04_aux_form5_composition_20261031/receipt.json'),
 ('hook1','results/direct_splitting_p04_aux65_composition_20261031/receipt.json'),
 ('hook2','results/direct_splitting_p04_aux_hook2_20261031/composition_receipt.json'),
 ('hook3','results/direct_splitting_p04_aux_hook3_20261031/composition_receipt.json'),
 ('hook4','results/direct_splitting_p04_aux_hook4_20261031/composition_receipt.json'),
 ('hook5','results/direct_splitting_p04_aux_hook5_20261031/composition_receipt.json')]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank(cols):return len(rref(cols,37)[1])

def main():
    d=json.loads(SOURCE.read_text());frozen=[Fraction(int(x),32) for g in d['groups'] for x in g['frozen_numerator_coordinates']]
    gauge=[[Fraction(x) for g in d['groups'] for x in g[field]] for field in ('gauge_left_coordinates','gauge_right_coordinates')]
    blocks=[];hashes={str(SOURCE.relative_to(ROOT)):sha(SOURCE)}
    for name,rel in FILES:
        p=ROOT/rel;d=json.loads(p.read_text());hashes[rel]=sha(p)
        cols=[[Fraction(x) for g in d['groups'] for x in g['candidate_coordinates'][j]] for j in range(d['candidate_compositions'])]
        blocks.append((name,cols))
    checks=0;winners=[];minimum=None
    for size in range(1,len(blocks)+1):
      for chosen in combinations(range(len(blocks)),size):
        cols=list(gauge)
        for i in chosen:cols+=blocks[i][1]
        r=rank(cols);rf=rank(cols+[frozen]);checks+=1
        if r==rf:winners.append({'irreps':[blocks[i][0] for i in chosen],'rank':r})
      if winners:
        minimum=size;break
    assert minimum is not None
    result={'passed':True,'minimum_irrep_type_cardinality':minimum,'subsets_checked':checks,
            'minimum_size_winners':winners,'input_sha256':hashes,
            'scope':'Exact rational 37-coordinate linear-span membership for all 11 X0 irreps, including fixed two gauge lifts. No full auxiliary closure or copy/dimension optimum.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(minimum,checks,len(winners));print(winners[:10])
if __name__=='__main__':main()
