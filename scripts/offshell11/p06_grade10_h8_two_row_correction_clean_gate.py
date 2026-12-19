#!/usr/bin/env python3
"""Two correction-clean grade-ten h8 rows from exact dressed-source reuse."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
NAMES=[
 'actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json',
 'actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-h8-dressed-raw-rank-preflight-v1.json',
 'actual-image-curvature-fourform-grade14-h6-q2-target-preflight.json',
 'actual-image-curvature-fourform-grade14-h6-geometric-target-preflight.json',
 'actual-image-curvature-fourform-grade14-h8-three-row-necessary-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-fifth-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-sixth-independent-audit.json',
 'actual-image-curvature-fourform-grade10-h6-n5-first-full-independent-audit-v1.json',
 'actual-image-selector-grade14-h6-n5-fourth-independent-audit.json',
 'actual-image-selector-grade18-h4-n3-first-row-independent-audit.json',
 'actual-image-selector-grade18-h4-n3-third-row-independent-audit.json',
 'actual-image-selector-grade18-h4-n1-weight-row-shortcut.json',
]
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-two-row-correction-clean-gate-v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 files=[BASE/x for x in NAMES]
 ds=[json.loads(p.read_text()) for p in files]
 assert all(d['passed'] for d in ds)
 h6,_,pre,q2,geom,_,n7a,n7b,n5a,n5b,n3a,n3b,n1=ds
 rows=[(54817,26898),(27031,5739)]
 entries=[]
 for row in rows:
  v=[next(r['value'] for r in e['rows'] if (r['input'],r['output'])==row)
     for e in q2['entries']+geom['entries']]
  assert len(v)==6 and v[0]%8==0
  entries.append([v[1],-v[0]//8,v[2],v[3],v[4],v[5]])
 assert rank(entries,6)==2
 assert all(tuple(r['unit_input_output'])==rows[i] and r['all_rows_zero']
            for i,d in enumerate((n7a,n7b)) for r in d['entries'])
 assert all(tuple(r['unit_input_output'])==rows[i] and r['all_rows_zero']
            for i,d in enumerate((n5a,n5b)) for r in d['entries'])
 assert all(tuple(r['unit_input_output'])==rows[i] and r['all_rows_zero']
            for i,d in enumerate((n3a,n3b)) for r in d['entries'])
 for row in rows:
  items=[e for e in n1['entries'] if e.get('unit_input')==row[0] and e.get('unit_output')==row[1] and 'sector' in e]
  assert len(items)==5 and all(e['first_nonzero_raw_weight_basis'] is None for e in items)
  assert [e['target_weight_columns_scanned_until_first_hit'] for e in items]==[24,63,63,135,351]
 idx=[1,2,3,16,17,18,30,35,37]
 dressedidx=idx[3:]
 branches={}
 for sign in ('plus','minus'):
  basis=[[Fraction(x) for x in r] for r in h6['branches'][sign]['remaining_source_basis']]
  assert len(basis)==22
  projection=[[v[i] for i in idx] for v in basis]
  assert rank(projection,9)==9
  dressed=[[v[i] for i in dressedidx] for v in basis]
  primitive=[[v[i] for v in basis] for i in idx[:3]]
  primitive_zero_coefficients=nullspace(primitive,22)
  assert len(primitive_zero_coefficients)==19
  dressed_on_primitive_zero=[
   [sum(c[j]*dressed[j][i] for j in range(22)) for i in range(6)]
   for c in primitive_zero_coefficients]
  assert rank(dressed_on_primitive_zero,6)==6
  selected=[[sum(entries[k][i]*dressed_on_primitive_zero[j][i] for i in range(6))
             for j in range(19)] for k in range(2)]
  assert rank(selected,19)==2
  branches[sign]={
   'post_h6_source_dimension':22,
   'nine_h8_coordinate_projection_rank':9,
   'primitive_three_coordinate_zero_subspace_dimension':19,
   'dressed_six_coordinate_rank_on_primitive_zero_subspace':6,
   'selected_target_rank_on_primitive_zero_subspace':2,
   'two_row_rank_lower_bound_for_all_nine_h8_sources':2,
   'necessary_remaining_dimension_upper_bound':20,
  }
 receipt={
  'schema':'p06-grade10-h8-two-row-correction-clean-gate-v1',
  'passed':True,
  'scope':'Two h8 selected rows have rank at least two on post-h6 C-constrained22D regardless unknown three primitive q2 theta14 row values, since all nine h8 coordinates project surjectively. Complete h7=N7+sN5+s^2N3+s^3N1 ambient correction vanishes on these two rows. Gives dimension at most20, not an explicit full h8 kernel or full selector.',
  'selected_rows':[list(x) for x in rows],
  'dressed_six_source_indices':dressedidx,
  'dressed_two_by_six_target_matrix':entries,
  'ambient_h7_correction':'N7+sN5+s^2N3+s^3N1',
  'raw_weight_counts_per_row':{'N7':477743,'N5':186679,'N3':24484,'N1':636},
  'branches':branches,
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
 }
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
