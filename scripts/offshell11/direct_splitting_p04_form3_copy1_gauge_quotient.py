#!/usr/bin/env python3
"""Exact p=e0 auxiliary form3 copy1 channel outside inherited A3 gauge image."""
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
OUT=BASE/'form3_copy1_old_gauge_quotient_v1.json'
CHAIN=BASE/'form3_old_a3_gauge_chain_v1.json'
GAUGE=ROOT/'docs/11d-offshell-work/P00/gauge-normalization.md'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 assert json.loads(CHAIN.read_text())['passed']
 form.RANK=3;form.TRIPLES=list(combinations(range(11),3))
 gamma,charge=form.gamma_data()
 rows=[];cell_checks=bad=0
 for j,tri in enumerate(form.TRIPLES):
  if 0 in tri:continue
  word=form.product(charge,form.word(gamma,(0,)+tri))
  row={}
  for spin,(beta,sg) in enumerate(word):row[beta,spin]=sg
  rows.append((j,tri,row))
  for spin in range(32):
   actual={(jj,beta):z for jj,beta,z in form.source_coefficients(charge,gamma,1,0,spin)}
   for beta in range(32):
    expected=row.get((beta,spin),0)
    bad+=actual.get((j,beta),0)!=expected
    cell_checks+=1
 assert len(rows)==120 and bad==0 and cell_checks==120*32*32
 offdiag_bad=0;diagonal=[]
 for i,(_,_,a) in enumerate(rows):
  diagonal.append(sum(z*z for z in a.values()))
  for _,_,b in rows[i+1:]:
   if sum(z*b.get(key,0) for key,z in a.items()):offdiag_bad+=1
 assert diagonal==[32]*120 and offdiag_bad==0
 # The inherited old A3 gauge map is p wedge Lambda_2. At p=e0 its
 # support is exactly the 45 triples containing 0 and has no spatial row.
 gauge_support=[j for j,tri in enumerate(form.TRIPLES) if 0 in tri]
 assert len(gauge_support)==45 and all(j not in gauge_support for j,_,_ in rows)
 first=rows[0]
 first_cell=next(iter(first[2].items()))
 result={'schema':'direct-splitting-p04-form3-copy1-old-gauge-quotient-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'gamma_source_sha256':sha(form.SOURCE),
  'form3_copy0_chain_sha256':sha(CHAIN),'old_gauge_normalization_sha256':sha(GAUGE),
  'momentum_axis':0,'copy1_spatial_target_rows':120,
  'copy1_source_cells_checked':cell_checks,'copy1_nonzero_cells':120*32,
  'copy1_source_mismatches':bad,'gram_diagonal':[32,120],
  'gram_offdiagonal_nonzero_count':offdiag_bad,'copy1_exact_rank':120,
  'old_A3_twoform_gauge_image_rank':45,'old_A3_twoform_gauge_support_indices':gauge_support,
  'copy1_first_nonzero':[first[0],list(first[1]),list(first_cell[0]),first_cell[1]],
  'one_entry_mutation':{'target_row':first[0],'cell':list(first_cell[0]),'delta':1,'gram_first_diagonal_after_mutation':32+2*first_cell[1]+1},
  'consequence':'At p=e0, auxiliary form3 copy1 X K_psi has a rank120 spatial-triple image disjoint from the standard inherited old A3 gauge image p wedge Lambda_2, which is supported on 45 time-containing triples. The twoform gauge map alone cannot absorb copy1.',
  'boundary':'This does not exclude an enlarged auxiliary gauge map with a four-form parameter acting by contraction, nor certify full gauge descent/closure or a physical quotient projector.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'rank':120,'old_gauge_rank':45}))


if __name__=='__main__':main()
