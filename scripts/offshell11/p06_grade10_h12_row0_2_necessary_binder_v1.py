#!/usr/bin/env python3
"""Exact selected h12 row and complete h11 ambient correction on h10 residual."""
import hashlib,json
from fractions import Fraction as F
from pathlib import Path
from p06_grade10_full38_post_h4_intersection import nullspace,rank
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'docs/11d-offshell-work/P06'
CORE=['actual-image-curvature-fourform-grade10-full38-stream-rank.json','actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json','actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json','actual-image-curvature-fourform-grade10-h10-q1-two-stage-crosscheck-v1.json','actual-image-curvature-fourform-grade10-h10-q3-pair-crosscheck-v1.json','actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json']
CORRECTION=[f'actual-image-curvature-fourform-grade10-h12-h11-n{n}-row0-2-independent-audit-v1.json' for n in (1,3,5,7,9,11)]
CONTROLS=['actual-image-curvature-fourform-grade10-h12-h11-lower-controls-independent-v1.json','actual-image-curvature-fourform-grade10-h12-h11-n7-control-independent-v1.json','actual-image-curvature-fourform-grade10-h12-h11-n9-n11-controls-independent-v1.json']
OUT=BASE/'actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 src,h10,h10ind,q1,q3,target=[json.loads((BASE/n).read_text()) for n in CORE]
 assert all(x['passed'] for x in (src,h10,h10ind,q1,q3,target))
 assert (target['input'],target['output'])==(0,2) and len(target['source_rows'])==21
 row=[0]*38
 for x in target['source_rows']:
  assert row[x['index']]==0
  row[x['index']]=x['raw_row_value']
 counts={};expected={1:636,3:24484,5:186679,7:477743,9:477743,11:186679}
 for n,name in zip(expected,CORRECTION):
  item=json.loads((BASE/name).read_text());assert item['passed']
  if n==1:
   actual=item['total_raw_target_weight_columns_per_row']
   assert item['rows'][0]['input']==0 and item['rows'][0]['output']==2
  else:
   assert len(item['entries'])==5
   assert all(x['all_rows_zero'] and x['unit_input_output']==[0,2] for x in item['entries'])
   actual=sum(x['raw_target_weight_columns'] for x in item['entries'])
  assert actual==expected[n]
  counts[f'N{n}']=actual
 assert all(json.loads((BASE/n).read_text())['passed'] for n in CONTROLS)
 branches={}
 for sign in ('plus','minus'):
  B=[[F(x) for x in v] for v in h10['branches'][sign]['remaining_source_basis']]
  assert len(B)==15 and rank(B,38)==15
  response=[sum(row[i]*v[i] for i in range(38)) for v in B]
  assert any(response)
  K=nullspace([response],15)
  R=[[sum(c[j]*B[j][i] for j in range(15)) for i in range(38)] for c in K]
  assert len(R)==14 and rank(R,38)==14
  W=[[sum(F(w['row'][i])*v[i] for i in range(38)) for v in R] for w in src['branches'][sign]['image_witnesses']]
  assert rank(W,14)==3
  branches[sign]={'post_h10_selected_source_dimension':15,'h12_literal_row_rank':1,'necessary_remaining_source_dimension':14,'nonnull_longitudinal_Fhat_rank_on_remaining_source':3,'remaining_source_basis':[[str(x) for x in v] for v in R]}
 receipt={'schema':'p06-grade10-h12-row0-2-necessary-binder-v1','passed':True,'status':'producer arithmetic; independent combined-binder audit pending','unit_input_output':[0,2],'full38_raw_target_row':row,'complete_h11_ambient_raw_target_weight_zero':counts,'branches':branches,'input_sha256':{str((BASE/n).relative_to(ROOT)):sha(BASE/n) for n in CORE+CORRECTION+CONTROLS},'scope':'One correction-clean necessary h12 row on the exact selected h10 15D source kernel, giving 15-to-14 in both branches while normalized nonnull image rank stays three. The complete h11 ambient N11+sN9+s²N7+s³N5+s⁴N3+s⁵N1 row functional is zero on every raw type768 highest target-weight basis, with separate unrestricted controls. Full grade-ten selector and image exclusion remain open.'}
 OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
