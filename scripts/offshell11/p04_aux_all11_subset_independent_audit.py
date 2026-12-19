#!/usr/bin/env python3
"""Independent exhaustive <=5-type bounded P04 span audit."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from p04_aux_form_span_generic_independent_audit import rank

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'all11_subset_search.json'
FROZEN=ROOT/'docs/11d-offshell-work/P04/charge-channels-20261030/frozen-defect-multiplicity.json'
OUT=BASE/'all11_subset_independent_audit.json'
SOURCES=(
 ('form0','direct_splitting_p04_aux_form0_composition_20261031/receipt.json'),
 ('form1','direct_splitting_p04_aux_form1_composition_20261031/receipt.json'),
 ('form2','direct_splitting_p04_aux55_composition_20261031/receipt.json'),
 ('form3','direct_splitting_p04_aux165_composition_20261031/receipt.json'),
 ('form4','direct_splitting_p04_aux330_composition_20261031/receipt.json'),
 ('form5','direct_splitting_p04_aux_form5_composition_20261031/receipt.json'),
 ('hook1','direct_splitting_p04_aux65_composition_20261031/receipt.json'),
 ('hook2','direct_splitting_p04_aux_hook2_20261031/composition_receipt.json'),
 ('hook3','direct_splitting_p04_aux_hook3_20261031/composition_receipt.json'),
 ('hook4','direct_splitting_p04_aux_hook4_20261031/composition_receipt.json'),
 ('hook5','direct_splitting_p04_aux_hook5_20261031/composition_receipt.json'),
)

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    source=json.loads(FROZEN.read_text())
    frozen=[Fraction(int(v),32) for g in source['groups'] for v in g['frozen_numerator_coordinates']]
    gauge=[[Fraction(v) for g in source['groups'] for v in g[key]]
           for key in ('gauge_left_coordinates','gauge_right_coordinates')]
    blocks=[];bindings={str(FROZEN.relative_to(ROOT)):sha(FROZEN)}
    for name,rel in SOURCES:
        path=ROOT/'results'/rel;d=json.loads(path.read_text());assert d['passed']
        rows=[[Fraction(v) for group in d['groups'] for v in group['candidate_coordinates'][i]]
              for i in range(d['candidate_compositions'])]
        assert all(len(v)==37 for v in rows)
        blocks.append((name,rows));bindings[str(path.relative_to(ROOT))]=sha(path)
    assert bindings==saved['input_sha256']
    winners=[];tested=0;max_rank_by_size={}
    for size in range(1,6):
        maximum=0
        for chosen in itertools.combinations(range(11),size):
            rows=list(gauge)
            for i in chosen:rows+=blocks[i][1]
            r=rank(rows);maximum=max(maximum,r)
            rf=rank(rows+[frozen]);tested+=1
            if r==rf:winners.append({'irreps':[blocks[i][0] for i in chosen],'rank':r})
        max_rank_by_size[str(size)]=maximum
        if size<5:assert not any(len(x['irreps'])==size for x in winners)
    assert tested==1023 and winners==saved['minimum_size_winners']
    assert len(winners)==9 and all('hook3' in x['irreps'] and 'hook4' in x['irreps'] for x in winners)
    result={'schema':'p04-aux-all11-subset-independent-audit-v1','passed':True,
            'subsets_checked':tested,'minimum_irrep_type_cardinality':5,
            'winning_subsets':winners,'maximum_candidate_plus_gauge_rank_by_size':max_rank_by_size,
            'input_sha256':bindings|{str(TARGET.relative_to(ROOT)):sha(TARGET)},
            'scope':'Exact 37-coordinate subset membership for the 11 tested irreps and two fixed gauge lifts. H4 covariance and complete Hom typing remain separate; five is a type-count minimum only in this bounded list, not a copy/dimension optimum or full off-shell theorem.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
