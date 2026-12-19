#!/usr/bin/env python3
"""Exact five-row raw h8 rank lower bound from six dressed source channels."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import rank


ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
NAMES=[
 'actual-image-curvature-fourform-grade10-full38-h6-three-row-necessary-binder-v2.json',
 'actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json',
 'actual-image-curvature-fourform-grade10-full38-source-manifest.json',
 'actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json',
 'actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json',
 'actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json',
 'actual-image-curvature-fourform-grade14-h6-geometric-jets.json',
 'actual-image-curvature-fourform-grade14-h6-three-row-necessary-independent-audit.json',
 'actual-image-curvature-fourform-grade14-h6-geometric-target-independent-audit.json',
]
OUT=BASE/'actual-image-curvature-fourform-grade10-h8-dressed-raw-rank-preflight-v1.json'


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def determinant(a):
 a=[[Fraction(x) for x in row] for row in a]
 n=len(a);out=Fraction(1)
 for k in range(n):
  hit=next((i for i in range(k,n) if a[i][k]),None)
  if hit is None:return Fraction(0)
  if hit!=k:a[k],a[hit]=a[hit],a[k];out=-out
  pivot=a[k][k];out*=pivot
  for i in range(k+1,n):
   factor=a[i][k]/pivot
   for j in range(k+1,n):a[i][j]-=factor*a[k][j]
 return out


def main():
 files=[BASE/x for x in NAMES]
 h6,_,manifest,target,copies,q2jets,geom,_,_=[json.loads(p.read_text()) for p in files]
 assert all(json.loads(p.read_text())['passed'] for p in files)
 cols=manifest['ordered_columns']
 idx=[1,2,3,16,17,18,30,35,37]
 assert len([c for c in cols if c['first_height']==8])==9
 assert all(cols[i]['first_height']==8 for i in idx)
 assert cols[16]['payload_sha256']==q2jets['entries'][1]['gpu_sha256']
 assert cols[18]['payload_sha256']==q2jets['entries'][2]['gpu_sha256']
 assert cols[17]['payload_sha256']==copies['entries'][1]['payload_sha256']
 assert copies['geometric_equals_factor_times_copy2']==-8
 assert [cols[i]['payload_sha256'] for i in (30,35,37)]==[e['gpu_sha256'] for e in geom['entries']]
 prior=target['selected_independent_rows']
 assert len(prior)==5
 rows=[[r['input'],r['output']] for r in prior]
 # Prior target column 0 is the geometric copy, equal to -8 times CUDA copy 2.
 dressed=[]
 for r in prior:
  v=r['values']
  assert len(v)==6
  dressed.append([Fraction(v[1]),Fraction(-v[0],8),Fraction(v[2]),Fraction(v[3]),Fraction(v[4]),Fraction(v[5])])
 assert rank(dressed,6)==5
 minor=determinant([row[:5] for row in dressed])
 assert minor
 branches={}
 for sign in ('plus','minus'):
  basis=[[Fraction(x) for x in row] for row in h6['branches'][sign]['remaining_source_basis']]
  assert len(basis)==22
  nine=[[v[i] for i in idx] for v in basis]
  assert rank(nine,9)==9
  # Any three primitive q2 theta14 target columns may be added: surjectivity
  # of the nine-coordinate projection preserves the rank-five dressed minor.
  six=[[v[i] for i in idx[3:]] for v in basis]
  response=[[sum(row[k]*six[j][k] for k in range(6)) for j in range(22)] for row in dressed]
  assert rank(response,22)==5
  branches[sign]={
   'post_h6_dimension':22,
   'nine_first_h8_coordinate_projection_rank':9,
   'six_dressed_only_five_row_rank':5,
   'full_nine_channel_five_row_raw_target_rank_lower_bound':5,
  }
 receipt={
  'schema':'p06-grade10-h8-dressed-raw-rank-preflight-v1',
  'passed':True,
  'scope':'Raw five-row rank lower bound on post-h6 constrained22D. Three primitive q2 theta14 target columns need not be known because nine source coordinates project surjectively. Complete h7=N7+sN5+s^2N3+s^3N1 correction is open; no selector dimension drop.',
  'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
  'selected_rows':rows,
  'h8_nine_coordinate_indices':idx,
  'dressed_six_coordinate_indices':idx[3:],
  'dressed_five_by_six_raw_target_matrix':[[str(x) for x in row] for row in dressed],
  'first_five_dressed_columns_determinant':str(minor),
  'branches':branches,
 }
 OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(',',':'))+'\n')
 print(OUT,sha(OUT))


if __name__=='__main__':main()
