#!/usr/bin/env python3
"""Independent final corrected grade-ten selected source-zero audit."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRODUCER=P06/"actual-image-curvature-fourform-grade10-corrected-complete-source-zero-final-binder-v1.json"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected-complete-source-zero-final-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
def load(name):
 p=P06/name;d=json.loads(p.read_text());assert d["passed"];return p,d
def rank(rows):
 piv={}
 for original in rows:
  row=[Q(x) for x in original]
  for p,b in sorted(piv.items()):
   if row[p]:z=row[p];row=[x-z*y for x,y in zip(row,b)]
  p=next((i for i,x in enumerate(row) if x),None)
  if p is not None:z=row[p];piv[p]=[x/z for x in row]
 return len(piv)
def det3(a):
 return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
prod=json.loads(PRODUCER.read_text());assert prod["passed"]
names={
 "nested":"actual-image-curvature-fourform-grade10-corrected-source-chain-nested-independent-v1.json",
 "raw":"actual-image-curvature-fourform-grade10-corrected3-h8-raw-three-row-independent-v1.json",
 "raw_producer":"actual-image-curvature-fourform-grade10-corrected3-h8-three-row-raw-binder-v1.json",
 "basis":"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json",
 "height":"actual-image-curvature-fourform-grade10-corrected3-height-independent-v1.json",
 "n1":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n1-ambient-independent-v1.json",
 "n3":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n3-ambient-independent-v1.json",
 "n5":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n5-ambient-independent-v1.json",
 "n7":"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n7-ambient-independent-v1.json",
 "n7_link":"actual-image-curvature-fourform-grade10-corrected3-h8-n7-producer-binding-independent-v1.json",
 "controls_low":"actual-image-curvature-fourform-grade10-corrected3-h8-w1w3-controls-independent-v1.json",
 "controls_high":"actual-image-curvature-fourform-grade10-corrected3-h8-w5w7-controls-independent-v1.json",
}
items={k:load(v) for k,v in names.items()}
paths=[PRODUCER]+[p for p,_ in items.values()]
for p,h in prod["input_sha256"].items():
 q=ROOT/p;assert q.exists() and sha(q)==h
rows=[[0,296],[1,3],[1,282]]
live=[1,2,3,16,17,18,30,35,37]
generic=items["height"][1]["heights"]["8"]["source_indices"]
omit=sorted(set(generic)-set(live))
assert len(generic)==21 and omit==[10,11,12,13,14,15,25,26,27,28,29,34]
raw=items["raw"][1];P=items["raw_producer"][1]
assert raw["literal_rows"]==P["literal_rows"]==rows
assert raw["h8_candidates"]==generic and raw["omitted_zero_indices"]==omit
assert P["h8_source_indices"]==live
for n,count in ((1,636),(3,24484),(5,186679),(7,477743)):
 d=items[f"n{n}"][1]
 assert d["literal_rows"]==rows and d["complete_raw_target_weight_columns"]==count
 assert d["three_row_response_rank"]==0
 assert d["per_sector_counts"]=={1:[24,63,63,135,351],
                                   3:[1197,2447,2447,4791,13602],
                                   5:[9560,18681,18681,35808,103949],
                                   7:[24770,47835,47835,91077,266226]}[n]
assert items["n7_link"][1]["input_sha256"][str(items["n7"][0].relative_to(ROOT))]==sha(items["n7"][0])
for key in ("controls_low","controls_high"):
 d=items[key][1];assert len(d["controls"])==6
 assert all(c["participating_record_count"]==1 and c["response"]==c["one_record_doubling_delta"]
            and c["response"]!=["0","0"] for c in d["controls"])
checks={}
for sign in ("plus","minus"):
 nested=items["nested"][1]["branches"][sign]
 assert nested["nested_exact_dimensions"]==[38,35,25,22,21,16,15,9,3]
 basis=[[Q(x) for x in row] for row in items["basis"][1]["branches"][sign]["conditional_joint_full38_source_basis"]]
 assert len(basis)==3 and rank(basis)==3 and all(len(v)==38 for v in basis)
 assert all(v[i]==0 for v in basis for i in omit)
 M=[[sum(Q(row[k])*v[live[k]] for k in range(9)) for v in basis]
    for row in P["full_nine_source_target_rows"]]
 delta=det3(M)
 assert delta and rank(M)==3 and str(delta)==raw["branches"][sign]["determinant"]
 assert str(delta)==prod["branches"][sign]["h8_exact_determinant"]
 assert prod["branches"][sign]["necessary_dimension_chain"]==[38,35,25,22,21,16,15,9,3,0]
 checks[sign]={"exact_chain":[38,35,25,22,21,16,15,9,3,0],"final_h8_determinant":str(delta),
               "full21_h8_omitted12_zero":True,"selected_source_kernel_dimension":0}
result={"schema":"p06-grade10-corrected-complete-source-zero-final-independent-v1","passed":True,
 "scope":"Independent corrected full38 source-chain nesting and exact final h8 determinant, complete generic h8 candidate coverage, complete raw h7 N1/N3/N5/N7 target-weight correction zeros on three literal rows, per-degree unrestricted positive/mutation controls, and immutable producer SHA binding. Thus the declared homogeneous grade10 strict regular-G4 common-parameter source satisfying these necessary null-selector rows is zero in both normalized nonnull branches. Mixed grades, other parent classes, closure and universal irreducibility remain open.",
 "branches":checks,"ambient_raw_columns_per_row":689542,"literal_rows":rows,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
