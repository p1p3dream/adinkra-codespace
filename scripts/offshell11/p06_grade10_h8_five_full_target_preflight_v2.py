#!/usr/bin/env python3
"""Five literal raw h8 target rows on all nine normalized source channels."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
NAMES=[
 'actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json',
 'actual-image-curvature-fourform-grade10-h8-three-row-necessary-binder-v1.json',
 'actual-image-curvature-fourform-grade10-h8-full-three-row-independent-binder-v1.json',
 'actual-image-curvature-fourform-grade10-h8-q2-two-additional-row-dual-target-v2.json',
 'actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json',
]
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-five-full-target-preflight-v2.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
 files=[BASE/x for x in NAMES];ds=[json.loads(p.read_text()) for p in files]
 assert all(d['passed'] for d in ds)
 h6,three,_,extra,prior=ds
 rows=[(54817,26898),(27031,5739),(2452,1641),(5864,10390),(5864,27070)]
 assert three['selected_rows']==[list(x) for x in rows[:3]]
 assert [(r['input'],r['output']) for r in extra['rows']]==rows[3:]
 values=three['nine_source_three_row_raw_target_matrix'][:]
 primitive_names=['q2-theta14-00010-copy1','q2-theta14-00010-copy2','q2-theta14-10100']
 for row,source in zip(rows[3:],extra['rows']):
  record=next(r for r in prior['selected_independent_rows'] if (r['input'],r['output'])==row)
  v=record['values']
  assert v[0]%8==0
  dressed=[v[1],-v[0]//8,*v[2:]]
  values.append([source['source_values'][name] for name in primitive_names]+dressed)
 assert len(values)==5 and all(len(row)==9 for row in values)
 assert rank(values,9)==5
 idx=three['nine_h8_source_indices']
 branches={}
 # Rebuild each post-h6 22D basis from saved h8 three-row 19D basis plus
 # the three source directions that were cut, via its parent receipt.
 for sign in ('plus','minus'):
  basis=[[Fraction(x) for x in v] for v in h6['branches'][sign]['remaining_source_basis']]
  projected=[[sum(row[k]*basis[j][idx[k]] for k in range(9)) for j in range(22)] for row in values]
  assert rank(projected,22)==5
  raw_null=nullspace(projected,22)
  assert len(raw_null)==17
  residual=[[sum(c[j]*basis[j][i] for j in range(22)) for i in range(38)] for c in raw_null]
  assert rank(residual,38)==17
  branches[sign]={
   'post_h6_dimension':22,
   'five_row_raw_target_rank':5,
   'raw_target_kernel_dimension_before_correction':17,
   'raw_target_kernel_basis':[[str(x) for x in v] for v in residual],
  }
 receipt={
  'schema':'p06-grade10-h8-five-full-target-preflight-v2',
  'passed':True,
  'scope':'Full nine-channel raw target rank five on five literal rows, post-h6 constrained22D. First three rows independently correction-clean; additional two rows require complete h7 N7+sN5+s^2N3+s^3N1 correction audits before any 22-to-17 selector claim.',
  'selected_rows':[list(x) for x in rows],
  'nine_source_raw_target_matrix':values,
  'nine_source_indices':idx,
  'branches':branches,
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
 }
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
