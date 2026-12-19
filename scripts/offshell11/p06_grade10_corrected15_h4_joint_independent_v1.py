#!/usr/bin/env python3
"""Independent full11-source h4 and later-six-row exact joint quotient."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
names=["actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json",
 "actual-image-curvature-fourform-grade10-h4-six-literal-source-matrix-independent-v2.json",
 "actual-image-curvature-fourform-grade10-h4-six-literal-row-reuse-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected-post-h6-872-later-chain-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-later-chain-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected9-h4-six-row-reprojection-preflight-v1.json"]
paths=[P06/n for n in names]
producer,matrix,ambient,parent,later,laterind,raw_preflight=[json.loads(p.read_text()) for p in paths]
assert all(x["passed"] for x in (producer,matrix,ambient,parent,later,laterind,raw_preflight))
assert laterind["input_sha256"][str(paths[4].relative_to(ROOT))]==sha(paths[4])
rows=[[Q(x) for x in row] for row in matrix["full38_raw_source_rows"]]
assert len(rows)==6 and all(len(row)==38 for row in rows)
assert rows==[[Q(x) for x in row] for row in raw_preflight["full38_raw_source_rows"]]
indices=[10,11,12,13,14,15,26,27,28,29,34]
assert [c["source_index"] for c in matrix["channels"]]==indices
assert all(all(row[j]==0 for j in range(38) if j not in indices) for row in rows)
assert producer["literal_h4_rows"]==ambient["literal_rows"]

def rref(rows,n):
 work=[list(map(Q,row)) for row in rows]
 piv=[];r=0
 for c in range(n):
  k=next((j for j in range(r,len(work)) if work[j][c]),None)
  if k is None:continue
  work[r],work[k]=work[k],work[r]
  z=work[r][c];work[r]=[x/z for x in work[r]]
  for j in range(len(work)):
   if j!=r and work[j][c]:
    z=work[j][c];work[j]=[a-z*b for a,b in zip(work[j],work[r])]
  piv.append(c);r+=1
  if r==len(work):break
 return work[:r],piv
def rank(rows,n):return len(rref(rows,n)[1])
def kernel(rows,n):
 red,piv=rref(rows,n)
 free=[c for c in range(n) if c not in piv]
 answer=[]
 for c in free:
  v=[Q(0)]*n;v[c]=1
  for i,p in enumerate(piv):v[p]=-red[i][c]
  answer.append(v)
 return answer

branches={}
for sign in ("plus","minus"):
 p=[[Q(x) for x in row] for row in parent["branches"][sign]["independent_kernel_basis"]]
 l=[[Q(x) for x in row] for row in later["branches"][sign]["full38_source_basis"]]
 assert len(p)==rank(p,38)==15 and len(l)==rank(l,38)==9
 assert rank(p+l,38)==15
 projected_p=[[sum(a*b for a,b in zip(row,v)) for v in p] for row in rows]
 projected_l=[[sum(a*b for a,b in zip(row,v)) for v in l] for row in rows]
 assert rank(projected_p,15)==rank(projected_l,9)==6
 source_coordinate=[[v[j] for v in l] for j in indices]
 assert rank(source_coordinate,9)==6
 k=kernel(projected_l,9)
 assert len(k)==3
 child=[[sum(coeff[i]*l[i][j] for i in range(9)) for j in range(38)] for coeff in k]
 assert rank(child,38)==3 and all(all(v[j]==0 for j in indices) for v in child)
 assert all(sum(a*b for a,b in zip(row,v))==0 for row in rows for v in child)
 expected=[[Q(x) for x in row] for row in producer["branches"][sign]["conditional_joint_full38_source_basis"]]
 assert len(expected)==3 and rank(expected,38)==rank(child+expected,38)==3
 branches[sign]={"prior_dimension":15,"h4_rank_on_prior15":6,"h4_rank_on_later9":6,
                 "h4_source_coordinate_rank_on_later9":6,"joint_necessary_dimension":3,
                 "all11_h4_source_coordinates_zero_on_joint3":True}
receipt={"schema":"p06-grade10-corrected15-h4-joint-independent-v1","passed":True,
 "scope":"Independent pair-factorized all11 h4 six-literal-row 6x38 source matrix, complete same-row h3 N1/N3 raw zeros and unrestricted controls, exact rank6 on corrected15 and rank6 on its later-six-row 9D subspace. Selected joint necessary source dimension3 both signs; all11 h4 source coordinates vanish on that 3D plane. No complete selector, h4 global target, later-height jet or parent verdict.",
 "literal_h4_rows":producer["literal_h4_rows"],"h4_source_indices":indices,"branches":branches,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
