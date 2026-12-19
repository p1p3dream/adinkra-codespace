#!/usr/bin/env python3
"""Independent exact nesting check for corrected grade-ten source bases."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected-source-chain-nested-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
def read(name):
 p=P06/name;d=json.loads(p.read_text());assert d["passed"];return p,d
def rank(rows):
 piv={}
 for orig in rows:
  a=[Q(x) for x in orig]
  for p,b in sorted(piv.items()):
   if a[p]:z=a[p];a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,x in enumerate(a) if x),None)
  if p is not None:z=a[p];piv[p]=[x/z for x in a]
 return len(piv)
stages=[
 (25,"actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json","post_h4_basis"),
 (22,"actual-image-curvature-fourform-grade10-h6-corrected-three-row-necessary-binder-v1.json","corrected_full38_source_basis"),
 (21,"actual-image-curvature-fourform-grade10-h6-row0-578-necessary-independent-v1.json","corrected21_full38_source_basis"),
 (16,"actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json","corrected_full38_source_basis"),
 (15,"actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json","independent_kernel_basis"),
 (9,"actual-image-curvature-fourform-grade10-corrected-post-h6-872-later-chain-v1.json","full38_source_basis"),
 (3,"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json","conditional_joint_full38_source_basis"),
]
audits=[
 "actual-image-curvature-fourform-grade10-full38-manifest-independent-audit-v1.json",
 "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
 "actual-image-curvature-fourform-grade10-post-h4-c-intersection-independent-audit-v1.json",
 "actual-image-curvature-fourform-grade10-h6-corrected-binder-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h6-row0-578-necessary-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-later-chain-independent-v1.json",
 "actual-image-curvature-fourform-grade10-corrected15-h4-joint-independent-v1.json",
]
paths=[];data={}
for name in audits:
 p,d=read(name);paths.append(p);data[name]=d
assert data[audits[0]]["complete_source_dimension"]==38
checks={}
for sign in ("plus","minus"):
 assert data[audits[1]]["branches"][sign]["C_exact_rank"]==3
 assert data[audits[1]]["branches"][sign]["C_kernel_dimension"]==35
 previous=None;dimensions=[38,35]
 for dim,name,key in stages:
  p,d=read(name);paths.append(p)
  basis=[[Q(x) for x in row] for row in d["branches"][sign][key]]
  assert len(basis)==dim and all(len(row)==38 for row in basis) and rank(basis)==dim
  if previous is not None:assert rank(previous+basis)==len(previous)
  previous=basis;dimensions.append(dim)
 assert dimensions==[38,35,25,22,21,16,15,9,3]
 checks[sign]={"nested_exact_dimensions":dimensions,"all_bases_width":38,"last_source_rank":rank(previous)}
result={"schema":"p06-grade10-corrected-source-chain-nested-independent-v1","passed":True,
 "scope":"Independent rational rank and parent-span checks for each saved corrected full38 source basis, from post-h4 dimension25 through final dimension3, both signs. Prior independently sealed row/ambient audits are hash-bound. This does not use or claim the final h8 correction quotient.",
 "branches":checks,"input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in set(paths)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
