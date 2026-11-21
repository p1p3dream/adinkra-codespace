#!/usr/bin/env python3
"""Restricted form3-only gauge-return obstruction on an old Lambda2 mode."""
import hashlib
import json
import mmap
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

BASE=ROOT/'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
OUT=BASE/'form3_gauge_return_restricted_v1.json'
CHAIN=BASE/'form3_old_a3_gauge_chain_v1.json'
SOLUTION=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
LAYOUT=ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json'


def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1<<20),b''):h.update(block)
 return h.hexdigest()


def main():
 assert json.loads(CHAIN.read_text())['passed']
 form.RANK=3;form.TRIPLES=list(combinations(range(11),3))
 gamma,_=form.gamma_data()
 coeff=[[Q(z) for z in row] for row in next(x for x in json.loads(SOLUTION.read_text())['per_irrep'] if x['irrep']=='form3')['coefficient_matrix']]
 tri=(0,1,2);j=form.TRIPLES.index(tri)
 layout=json.loads(LAYOUT.read_text())['formats']['QGAUGEP1']
 source=ROOT/layout['path'];assert sha(source)==layout['sha256']
 old_nonzero=aux_nonzero=0
 selected=[(0,1,14),(0,3,16)];rows=[]
 with source.open('rb') as f:
  with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
   words=memoryview(mem)[10407968:].cast('i')
   try:
    for alpha in range(32):
     for u in range(11):
      for spin in range(32):
       old=int(words[(alpha*352+u*32+spin)*231+66+j])
       old_nonzero+=old!=0
       y=[sum(coeff[r][k]*form.y_entry(gamma,order,tri,0,u,alpha,spin) for k,order in enumerate(form.ORDERS)) for r in (0,1)]
       if u>=1:aux_nonzero+=any(y)
       if (alpha,u,spin) in selected:
        rows.append({'cell':[alpha,u,spin],'old_raw_six_FB':old,'aux_returns':[str(z) for z in y]})
   finally:words.release()
 assert old_nonzero==0 and len(rows)==2 and aux_nonzero==320
 rows.sort(key=lambda r:selected.index(tuple(r['cell'])))
 a=[Q(x) for x in rows[0]['aux_returns']];b=[Q(x) for x in rows[1]['aux_returns']]
 det=a[0]*b[1]-a[1]*b[0]
 assert a==[Q(21,2),Q(9,4)] and b==[Q(3,2),Q(9,4)] and det==Q(81,4)
 result={'schema':'direct-splitting-p04-form3-gauge-return-restricted-v1','passed':True,
  'script_sha256':sha(Path(__file__)),'form3_chain_sha256':sha(CHAIN),
  'aux_solution_sha256':sha(SOLUTION),'legacy_source_sha256':sha(source),
  'gamma_source_sha256':sha(form.SOURCE),
  'old_gauge_mode':'Lambda_12=1 at p=e0, so old A3 raw input triple(0,1,2)=1',
  'old_return_checked_cells':32*352,'old_return_nonzero_cells':old_nonzero,
  'aux_transverse_nonzero_cells':aux_nonzero,'selected_rows':rows,
  'two_aux_return_determinant':str(det),
  'one_cell_mutation':{'row':0,'aux_copy0_delta':1,'determinant_after_mutation':str(det+b[1])},
  'consequence':'Old A3 return vanishes on this gauge mode, whereas the two auxiliary form3 return maps are linearly independent on two transverse old-gravitino cells. A gauge variation supported only on the old A3 plus these two auxiliary form3 copies cannot have any nonzero auxiliary form3 component and remain in the unchanged old-gravitino gauge image.',
  'boundary':'Other auxiliary gauge shifts, added fermionic gauge fields, altered return arrows and a full chain-map solve may cancel this restricted defect. This is not a full gauge-descent no-go.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(json.dumps({'path':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),'determinant':str(det)}))


if __name__=='__main__':main()
