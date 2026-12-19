#!/usr/bin/env python3
"""Independent primal h8 input1 Clifford/PBW check for nine live sources."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np
import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-input1-primal-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-q2-input1-three-dual-v1.json"
dressed_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-input1-allcharge-v1.json"
source_path=P06/"actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json"
old_path=P06/"actual-image-curvature-fourform-grade14-h6-six-source-target-rank.json"
joint_path=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
prior_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-q2-primal-independent-v1.json"
paths=[producer_path,dressed_path,source_path,old_path,joint_path,prior_path,fock.GAMMA,fock.PBW]
producer,dressed,source,old,joint,prior=[json.loads(p.read_text()) for p in paths[:6]]
assert all(x["passed"] for x in (producer,dressed,source,old,joint,prior))
gb=fock.GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
rotor=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
local=[(int(rotor[i,i]),int(rotor[i,16+i]),int(rotor[16+i,i]),int(rotor[16+i,16+i])) for i in range(16)]
signs=[int(rotor[16+i,i]) for i in range(16)]
assert all(a==d==1 and b==-c and abs(c)==1 for a,b,c,d in local)
states,starts,sizes,offsets,matrix=fock.load_pbw();inv={s:i for i,s in enumerate(states)}
outputs=[3,282,297]
reverse={};by_mid={}
for output in outputs:
 col=inv[output];row={}
 for i,state in enumerate(states):
  k=col-starts[i]
  if 0<=k<sizes[i]:
   raw=matrix[offsets[i]+k];assert raw%256==0
   z=raw//256+(660 if i==col else 0)
   if z:row[state]=z;by_mid.setdefault(state,[]).append((output,z))
 reverse[output]=row
assert [[list(x) for x in sorted(reverse[o].items())] for o in outputs]==[r["pbw_reverse"] for r in producer["rows"]]
right={0:-2,32769:1}
def contract(items,scale):
 totals={o:0 for o in outputs};hits={o:0 for o in outputs}
 for mask,value in items:
  for state,rf in right.items():
   step,mid=fock.direct_term_action(mask,state)
   if step and mid in by_mid:
    for output,pbw in by_mid[mid]:
     totals[output]+=value*rf*step*pbw;hits[output]+=1
 assert all(v%scale==0 for v in totals.values())
 return [totals[o]//scale for o in outputs],hits

primitive=[];stats=[]
for entry in source["entries"]:
 path=ROOT/entry["payload"];assert sha(path)==entry["payload_sha256"]
 formal=read(path,b"P06F14I1")
 _,split=selected_radical(formal,8,[-s for s in signs],materialize=True)
 split={m:v for m,v in split.items() if v}
 unit,groups=factorized_unit_numerator(split,local)
 values,hits=contract(unit.items(),1024)
 primitive.append(values);paths.append(path)
 stats.append({"name":entry["name"],"formal_terms":len(formal),"split_terms":len(split),"unit_terms":len(unit),"pair_groups":groups,"values":values,"hits":hits})
 print("primitive",entry["name"],values,flush=True)

def records(path):
 blob=path.read_bytes();assert blob[:8]==b"P06F14O1"
 n,=struct.unpack_from("<I",blob,8);assert len(blob)==12+12*n
 return list(struct.iter_unpack("<Iq",memoryview(blob)[12:]))
scales=[128,128,128,32,8,2]
oldvals=[];dstats=[]
for item,scale in zip(old["sources"],scales):
 path=P06/f"actual-image-curvature-fourform-grade14-{item['name']}-h6-forward-numerator.bin"
 assert sha(path)==item["numerator_sha256"]
 terms=records(path);assert len(terms)==item["unit_terms"]
 values,hits=contract(terms,scale)
 oldvals.append(values);paths.append(path)
 dstats.append({"name":item["name"],"unit_terms":len(terms),"values":values,"hits":hits})
 print("dressed archive",item["name"],values,flush=True)
rows=[]
for r,output in enumerate(outputs):
 oldrow=[oldvals[k][r] for k in range(6)]
 assert oldrow[0]%8==0
 dressrow=[oldrow[1],-oldrow[0]//8,*oldrow[2:]]
 rows.append([primitive[c][r] for c in range(3)]+dressrow)
 assert dressrow=={x["output"]:x["values"] for x in dressed["dressed_source_output_rows"]}[output]
assert rows==producer["full_nine_source_rows"]

def rank(a):
 piv={}
 for orig in a:
  row=list(orig)
  for p in sorted(piv):
   if row[p]:
    q=row[p];row=[v-q*w for v,w in zip(row,piv[p])]
  p=next((i for i,v in enumerate(row) if v),None)
  if p is not None:
   q=row[p];piv[p]=[v/q for v in row]
 return len(piv)
indices=producer["source_indices"];assert indices==[1,2,3,16,17,18,30,35,37]
prior_row=prior["full_nine_source_rows"][1]
branches={}
for sign in ("plus","minus"):
 basis=[[Q(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
 projected=[[sum(row[k]*v[indices[k]] for k in range(9)) for v in basis] for row in rows]
 assert [[str(x) for x in row] for row in projected]==producer["branches"][sign]["selected3_responses"]
 oldprojected=[sum(prior_row[k]*v[indices[k]] for k in range(9)) for v in basis]
 assert rank(projected)==2 and rank([oldprojected]+projected)==3
 branches[sign]={"input1_rank":2,"joint_input0_296_rank":3,"input1_responses":[[str(x) for x in row] for row in projected],"input0_296_response":[str(x) for x in oldprojected]}
receipt={"schema":"p06-grade10-corrected3-h8-input1-primal-independent-v1","passed":True,
 "scope":"Independent full nine-channel input1 raw h8 Clifford/PBW replay, with primitive formal-to-N8 inverse rotor then unit forward rotor, six archived dressed unit sources and all PBW reverse states. Three input1 rows rank2 and together with input0 output296 have rank3 on corrected joint3 both signs. This is raw target only; complete h7 correction and selector quotient remain open.",
 "right_q_input1":right,"pbw_reverse":{str(k):sorted(v.items()) for k,v in reverse.items()},"outputs":outputs,"primitive":stats,"dressed_archive":dstats,"full_nine_rows":rows,"branches":branches,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
