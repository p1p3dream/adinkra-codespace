#!/usr/bin/env python3
"""Independent formal-height coordinate census on corrected joint3 source."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-height-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
names=["actual-image-curvature-fourform-grade10-corrected3-height-preflight-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json",
 "actual-image-curvature-fourform-grade10-full38-source-manifest.json"]
paths=[P06/n for n in names]
producer,joint,jointind,manifest=[json.loads(p.read_text()) for p in paths]
assert all(x["passed"] for x in (producer,joint,jointind,manifest))
def rank(rows):
 pivots={}
 for original in rows:
  row=[Q(x) for x in original]
  for p in sorted(pivots):
   if row[p]:
    z=row[p];row=[a-z*b for a,b in zip(row,pivots[p])]
  p=next((i for i,z in enumerate(row) if z),None)
  if p is not None:
   z=row[p];pivots[p]=[x/z for x in row]
 return len(pivots)
report={}
for h in range(0,27,2):
 indices=[]
 for i,source in enumerate(manifest["ordered_columns"]):
  q,d,s=source["q"],source["formal_degree"],source["s_power"]
  for n in range(17):
   order=q-1+n-d//2
   if 0<=d-n<=16 and order%2==0 and order//2>=s and n+order==h:
    indices.append(i)
 assert indices==producer["heights"][str(h)]["source_indices"]
 ranks={}
 for sign in ("plus","minus"):
  basis=[[Q(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
  assert len(basis)==rank(basis)==3
  r=rank([[v[i] for v in basis] for i in indices])
  assert r==producer["heights"][str(h)]["formal_coordinate_rank"][sign]
  ranks[sign]=r
 report[str(h)]={"candidate_blocks":len(indices),"source_indices":indices,"coordinate_ranks":ranks}
assert all(report[str(h)]["coordinate_ranks"]=={"plus":0,"minus":0} for h in (0,2,4,6))
assert report["8"]["coordinate_ranks"]=={"plus":3,"minus":3}
receipt={"schema":"p06-grade10-corrected3-height-independent-v1","passed":True,
 "scope":"Independent full38 formula enumeration with 0<=formal_degree-radical_degree<=16 and explicit s-power order bound. On the certified selected-row joint3 source plane, h0/h2/h4/h6 formal coordinates vanish and h8 coordinates have rank3 both signs. Formal possibility only; actual filtered jets, correction-clean targets and selector remain open.",
 "first_formally_possible_source_height":8,"heights":report,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
