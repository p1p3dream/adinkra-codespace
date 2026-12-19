#!/usr/bin/env python3
"""Independent full-candidate selected h10/h12/h14 four-row rank replay."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
names=[
 "actual-image-curvature-fourform-grade10-corrected-later-four-row-chain-v1.json",
 "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-independent-v3.json",
 "actual-image-curvature-fourform-grade10-h10-corrected-post-h8-two-row-binder-v3.json",
 "actual-image-curvature-fourform-grade10-h10-full17-row1-3-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-independent-audit-v1.json",
 "actual-image-curvature-fourform-grade10-h14-full17-row2452-1641-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h14-full17-row27031-5739-independent-v1.json",
 "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json",
 "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
]
paths=[P06/n for n in names]
producer,h10audit,h10,a10,ambient10,a12,ambient12,a14,b14,ambient14,manifest=[json.loads(p.read_text()) for p in paths]
assert all(x["passed"] for x in (producer,h10audit,h10,a10,ambient10,a12,ambient12,a14,b14,ambient14,manifest))
assert h10audit["producer_sha256"]==sha(paths[2])
assert ambient10["complete_h9_ambient_raw_weight_counts"]==[636,24484,186679,477743,477743]
assert len(ambient12["all_six_ambient_corrections"])==6 and all(ambient12["all_six_ambient_corrections"].values())
assert ambient14["new_h13_raw_weight_counts_each_row"]=={"N11":186679,"N13":24484}

def expected(height):
 result=[]
 for index,source in enumerate(manifest["ordered_columns"]):
  q,d,s=source["q"],source["formal_degree"],source["s_power"]
  for n in range(17):
   twice=q-1+n-d//2
   if 0<=d-n<=16 and twice%2==0 and twice//2>=s and n+twice==height:
    result.append(index)
 return result

def full_row(receipt,height):
 entries=receipt["source_rows"]
 indices=[e.get("index",e.get("source_index")) for e in entries]
 assert indices==expected(height)
 row=[Fraction(0)]*38
 for e,i in zip(entries,indices):row[i]=Fraction(e["raw_row_value"])
 return row,indices

source_receipts=[a10,a12,a14,b14]
heights=[10,12,14,14]
literals=[[1,3],[0,2],[2452,1641],[27031,5739]]
rows=[];index_sets=[]
for receipt,height,literal in zip(source_receipts,heights,literals):
 row,indices=full_row(receipt,height)
 rows.append(row);index_sets.append(indices)
assert [len(x) for x in index_sets]==[17,21,17,17]
assert [item["literal_row"] for item in producer["selected_rows"]]==literals
assert [[Fraction(x) for x in item["full38_raw_source_row"]] for item in producer["selected_rows"]]==rows

def rank(matrix):
 pivots={}
 for original in matrix:
  row=list(original)
  for p in sorted(pivots):
   if row[p]:
    z=row[p];row=[a-z*b for a,b in zip(row,pivots[p])]
  p=next((j for j,z in enumerate(row) if z),None)
  if p is not None:
   z=row[p];pivots[p]=[x/z for x in row]
 return len(pivots)

branches={}
for sign in ("plus","minus"):
 basis=[[Fraction(x) for x in v] for v in h10["branches"][sign]["corrected_full38_source_basis"]]
 assert len(basis)==rank(basis)==14
 projected=[[sum(x*y for x,y in zip(row,v)) for v in basis] for row in rows]
 ranks=[rank(projected[:i]) for i in range(1,5)]
 assert ranks==[1,2,3,4]==producer["branches"][sign]["successive_extra_row_ranks"]
 residual=[[Fraction(x) for x in v] for v in producer["branches"][sign]["corrected_full38_source_basis"]]
 assert len(residual)==rank(residual)==10
 assert all(sum(x*y for x,y in zip(row,v))==0 for row in rows for v in residual)
 branches[sign]={"start_dimension":14,"ranks":ranks,"necessary_dimension":10}

receipt={"schema":"p06-grade10-corrected-later-four-row-chain-independent-v1","passed":True,
 "scope":"Independent full38 17/21/17/17 generic-source enumeration, exact literal row assembly and rational rank4 on the certified corrected post-h10 14D basis. Independent same-literal ambient h9/h11/h13 binders are referenced. This is the historical corrected14-to10 selected-row chain before the new h6 row0-to872 reprojected path; no full selector or parent-class verdict.",
 "literal_rows":literals,"candidate_indices":index_sets,"branches":branches,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
