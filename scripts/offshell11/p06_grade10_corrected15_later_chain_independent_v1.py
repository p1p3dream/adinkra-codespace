#!/usr/bin/env python3
"""Independent exact six-row h10/h12/h14 projection on corrected15 source."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected15-later-chain-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
names=["actual-image-curvature-fourform-grade10-corrected-post-h6-872-later-chain-v1.json",
 "actual-image-curvature-fourform-grade10-h6-row0-872-necessary-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json",
 "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-independent-v3.json",
 "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-v1.json",
 "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-independent-v1.json"]
paths=[P06/n for n in names]
producer,parent,h10,h10ind,later,laterind=[json.loads(p.read_text()) for p in paths]
assert all(d["passed"] for d in (producer,parent,h10,h10ind,later,laterind))
assert h10ind["producer_sha256"]==sha(paths[2])
assert laterind["input_sha256"][str(paths[4].relative_to(ROOT))]==sha(paths[4])
rows=[[Q(x) for x in r] for r in h10["full38_target_rows"]]+[[Q(x) for x in x["full38_raw_source_row"]] for x in later["selected_rows"]]
assert len(rows)==6 and all(len(r)==38 for r in rows)
assert producer["selected_rows"]==h10["selected_rows"]+[x["literal_row"] for x in later["selected_rows"]]
def rank(rows):
 pivots={}
 for original in rows:
  row=list(original)
  for p in sorted(pivots):
   if row[p]:
    z=row[p];row=[a-z*b for a,b in zip(row,pivots[p])]
  p=next((i for i,z in enumerate(row) if z),None)
  if p is not None:
   z=row[p];pivots[p]=[x/z for x in row]
 return len(pivots)
branches={}
for sign in ("plus","minus"):
 basis=[[Q(x) for x in v] for v in parent["branches"][sign]["independent_kernel_basis"]]
 assert len(basis)==rank(basis)==15
 projected=[[sum(a*b for a,b in zip(r,v)) for v in basis] for r in rows]
 prefix=[rank(projected[:i]) for i in range(1,7)]
 assert prefix==list(range(1,7))==producer["branches"][sign]["rank_prefix"]
 child=[[Q(x) for x in v] for v in producer["branches"][sign]["full38_source_basis"]]
 assert len(child)==rank(child)==9
 assert all(sum(a*b for a,b in zip(r,v))==0 for r in rows for v in child)
 assert rank(basis+child)==15
 branches[sign]={"prior_dimension":15,"successive_ranks":prefix,"necessary_dimension":9}
receipt={"schema":"p06-grade10-corrected15-later-chain-independent-v1","passed":True,
 "scope":"Exact independent rational projection of complete audited h10/h12/h14 source rows on the certified corrected15 post-h6-row872 source basis. Six rows rank6 and leave nine necessary directions both signs; inherited same-literal h9/h11/h13 ambient audits are bound through the independent source-row receipts. No full selector or parent verdict.",
 "selected_rows":producer["selected_rows"],"branches":branches,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
