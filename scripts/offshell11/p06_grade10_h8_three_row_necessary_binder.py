#!/usr/bin/env python3
"""Exact grade-ten h8 three-row necessary reduction on post-h6 source space."""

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
 'actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json',
 'actual-image-curvature-fourform-grade10-h8-q2-three-row-dual-target-v1.json',
 'actual-image-curvature-fourform-grade10-h8-reused-grade14-row2452-target-v1.json',
 'actual-image-curvature-fourform-grade14-h6-q2-target-preflight.json',
 'actual-image-curvature-fourform-grade14-h6-geometric-target-preflight.json',
 'actual-image-curvature-fourform-grade14-h8-three-row-necessary-reduction.json',
 'actual-image-curvature-fourform-grade14-h8-three-row-necessary-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-fifth-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-sixth-independent-audit.json',
 'actual-image-selector-grade14-h8-n7-seventh-independent-audit.json',
]
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 files=[BASE/x for x in NAMES];ds=[json.loads(p.read_text()) for p in files]
 assert all(d['passed'] for d in ds)
 h6,_,_,primitive,extra,q2,geom,prior,_,n7a,n7b,n7c=ds
 rows=[(54817,26898),(27031,5739),(2452,1641)]
 assert [(e['input'],e['output']) for e in primitive['rows']]==rows
 assert (extra['literal_row']==list(rows[2]))
 assert prior['correction_rows_zero'] and set((e['input'],e['output']) for e in prior['selected_rows'])==set(rows)
 for d,row in zip((n7a,n7b,n7c),rows):
  entries=d['entries'];assert len(entries)==5
  assert [e['raw_target_weight_columns'] for e in entries]==[24770,47835,47835,91077,266226]
  assert all(e['all_rows_zero'] and e['unit_input_output']==list(row) for e in entries)
 source_names=['q2-theta14-00010-copy1','q2-theta14-00010-copy2','q2-theta14-10100']
 allrows=[]
 for row,entry in zip(rows,primitive['rows']):
  if row==rows[2]:dressed=extra['grade10_six_dressed_source_values']
  else:
   values=[next(r['value'] for r in e['rows'] if (r['input'],r['output'])==row)
           for e in q2['entries']+geom['entries']]
   assert len(values)==6 and values[0]%8==0
   dressed=[values[1],-values[0]//8,*values[2:]]
  allrows.append([entry['source_values'][name] for name in source_names]+dressed)
 assert rank(allrows,9)==3
 idx=[1,2,3,16,17,18,30,35,37]
 branches={}
 for sign in ('plus','minus'):
  priorbasis=[[Fraction(x) for x in v] for v in h6['branches'][sign]['remaining_source_basis']]
  assert len(priorbasis)==22
  projected=[[sum(row[k]*priorbasis[j][idx[k]] for k in range(9)) for j in range(22)]
             for row in allrows]
  assert rank(projected,22)==3
  null=nullspace(projected,22);assert len(null)==19
  residual=[[sum(c[j]*priorbasis[j][i] for j in range(22)) for i in range(38)] for c in null]
  assert rank(residual,38)==19
  branches[sign]={
   'post_h6_dimension':22,
   'selected_h8_target_rank':3,
   'necessary_remaining_dimension':19,
   'remaining_source_basis':[[str(x) for x in row] for row in residual],
  }
 receipt={
  'schema':'p06-grade10-h8-three-row-necessary-binder-v1',
  'passed':True,
  'scope':'Exact selected-row h8 necessary reduction 22-to-19 on complete strict regular-G4 g10 nonnull C kernel, common A prime. Same-row complete ambient h7=N7+sN5+s^2N3+s^3N1 zero reuses independently sealed grade14 h8 correction checks. Later heights and full selector open.',
  'selected_rows':[list(x) for x in rows],
  'nine_h8_source_indices':idx,
  'nine_source_three_row_raw_target_matrix':allrows,
  'complete_h7_ambient_correction':'N7+sN5+s^2N3+s^3N1',
  'raw_weight_counts_per_row':prior['raw_target_weight_columns_per_row'],
  'branches':branches,
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
 }
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
