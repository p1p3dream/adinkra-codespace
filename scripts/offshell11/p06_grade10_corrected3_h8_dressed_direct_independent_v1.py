#!/usr/bin/env python3
"""Direct monomial/PBW holdouts for six dressed h8 channels on joint3."""
from __future__ import annotations
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import struct

import p06_grade24_h3_f1_probe as fock

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-direct-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-input0-allcharge-v1.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
joint_path=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
joint=json.loads(joint_path.read_text());assert joint["passed"]
old_path=P06/"actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
old=json.loads(old_path.read_text());assert old["passed"]
outputs=[2,296,386]
expected={row["output"]:row["values"] for row in producer["dressed_source_output_rows"]}
assert all(out in expected for out in outputs)
states,starts,sizes,offsets,matrix=fock.load_pbw()
inverse={state:i for i,state in enumerate(states)}
reverse={}
for output in outputs:
 col=inverse[output]
 sparse={}
 for row,state in enumerate(states):
  shift=col-starts[row]
  if 0<=shift<sizes[row]:
   raw=matrix[offsets[row]+shift]
   assert raw%256==0
   z=raw//256+(660 if row==col else 0)
   if z:sparse[state]=z
 reverse[output]=sparse
assert all(reverse[o]=={o:660} for o in outputs)

def records(path):
 blob=path.read_bytes();assert blob[:8]==b"P06F14O1"
 n,=struct.unpack_from("<I",blob,8)
 assert len(blob)==12+12*n
 return list(struct.iter_unpack("<Iq",memoryview(blob)[12:]))

scales=[128,128,128,32,8,2]
oldvalues=[];paths=[producer_path,joint_path,old_path,fock.PBW]
hits=[]
for item,scale in zip(old["sources"],scales):
 path=P06/f"actual-image-curvature-fourform-grade14-{item['name']}-h6-forward-numerator.bin"
 assert sha(path)==item["numerator_sha256"]
 terms=records(path);assert len(terms)==item["unit_terms"] and all(v%scale==0 for _,v in terms)
 values=[];count=[]
 for output in outputs:
  total=0;h=0
  for mask,numerator in terms:
   step,mid=fock.direct_term_action(mask,32768)
   if step and mid in reverse[output]:
    total-=numerator*step*reverse[output][mid];h+=1
  assert total%scale==0
  values.append(total//scale);count.append(h)
 oldvalues.append(values);hits.append(count);paths.append(path)

dressed={}
for index,output in enumerate(outputs):
 row=[oldvalues[k][index] for k in range(6)]
 assert row[0]%8==0
 values=[row[1],-row[0]//8,*row[2:]]
 assert values==expected[output]
 dressed[output]=values

indices=producer["dressed_source_indices"]
assert indices==[16,17,18,30,35,37]
def determinant3(a):
 return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
branches={}
for sign in ("plus","minus"):
 basis=[[Q(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
 assert len(basis)==3
 M=[[sum(dressed[o][k]*basis[j][indices[k]] for k in range(6)) for j in range(3)] for o in outputs]
 assert [[str(x) for x in row] for row in M]==[r["response"] for r in producer["branches"][sign]["dressed_only_witness_rows"]]
 det=determinant3(M);assert det
 branches[sign]={"witness_rows":outputs,"determinant":str(det),"dressed_raw_rank":3}
receipt={"schema":"p06-grade10-corrected3-h8-dressed-direct-independent-v1","passed":True,
 "scope":"Independent archived six-unit-numerator direct Clifford monomial action and full PBW reverse on three literal input0 outputs, including geometric dressed copy2=-old copy1/8. Dressed-only h8 raw target rank3 on corrected joint3 in both signs. Primitive q2 h8 channels and complete h7 ambient correction remain open; no selector reduction.",
 "outputs":outputs,"dressed_source_indices":indices,"dressed_values":dressed,"direct_hits_by_old_source":hits,
 "branches":branches,"input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
