#!/usr/bin/env python3
"""Independent primal two-rotor q2 h8 raw rows and corrected3 projection."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-q2-primal-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-q2-input0-three-dual-v1.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
source_path=P06/"actual-image-curvature-fourform-grade10-h8-q2-formal-sources-v1.json"
source=json.loads(source_path.read_text());assert source["passed"]
dressed_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-dressed-direct-independent-v1.json"
dressed=json.loads(dressed_path.read_text());assert dressed["passed"]
joint_path=P06/"actual-image-curvature-fourform-grade10-corrected15-h4-joint-quotient-preflight-v1.json"
joint=json.loads(joint_path.read_text());assert joint["passed"]
gb=fock.GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
rotor=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
local=[(int(rotor[i,i]),int(rotor[i,16+i]),int(rotor[16+i,i]),int(rotor[16+i,16+i])) for i in range(16)]
signs=[int(rotor[16+i,i]) for i in range(16)]
assert all(a==d==1 and b==-c and abs(c)==1 for a,b,c,d in local)
states,starts,sizes,offsets,matrix=fock.load_pbw();inv={s:i for i,s in enumerate(states)}
outputs=[2,296,386];reverse={}
for output in outputs:
 col=inv[output]; row={}
 for i,state in enumerate(states):
  k=col-starts[i]
  if 0<=k<sizes[i]:
   raw=matrix[offsets[i]+k];assert raw%256==0
   z=raw//256+(660 if i==col else 0)
   if z:row[state]=z
 assert row=={output:660}
 reverse[output]=row

paths=[producer_path,source_path,dressed_path,joint_path,fock.GAMMA,fock.PBW]
columns=[];stats=[]
for entry in source["entries"]:
 path=ROOT/entry["payload"];assert sha(path)==entry["payload_sha256"]
 formal=read(path,b"P06F14I1")
 # The formal source is in the pre-boost basis.  Its filtered split jet uses
 # the inverse rotor I-G, whereas the split-to-unit transport uses I+G.
 meta,numerator=selected_radical(formal,8,[-s for s in signs],materialize=True)
 assert numerator
 split={m:v for m,v in numerator.items() if v}
 unit,groups=factorized_unit_numerator(split,local)
 totals={o:0 for o in outputs};hits={o:0 for o in outputs}
 for mask,value in unit.items():
  step,mid=fock.direct_term_action(mask,32768)
  if step and mid in totals:
   totals[mid]-=value*step*660
   hits[mid]+=1
 assert all(v%1024==0 for v in totals.values())
 vals=[totals[o]//1024 for o in outputs]
 columns.append(vals)
 stats.append({"source_name":entry["name"],"formal_terms":len(formal),"split_terms":len(split),
               "unit_terms":len(unit),"pair_groups":groups,"direct_hits":hits,"values":vals})
 paths.append(path)
 print(entry["name"],len(split),len(unit),vals,flush=True)
assert [s["source_name"] for s in stats]==[e["name"] for e in source["entries"]]
for i,output in enumerate(outputs):
 expected=[producer["rows"][i]["primitive_values"][e["name"]] for e in source["entries"]]
 assert [col[i] for col in columns]==expected

indices=producer["source_indices"]
assert indices==[1,2,3,16,17,18,30,35,37]
dress=dressed["dressed_values"]
full=[[columns[c][r] for c in range(3)]+dress[str(outputs[r])] if str(outputs[r]) in dress else
      [columns[c][r] for c in range(3)]+dress[outputs[r]] for r in range(3)]
assert full==producer["full_nine_source_rows"]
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
 basis=[[Q(x) for x in v] for v in joint["branches"][sign]["conditional_joint_full38_source_basis"]]
 M=[[sum(row[k]*v[indices[k]] for k in range(9)) for v in basis] for row in full]
 assert [[str(x) for x in row] for row in M]==producer["branches"][sign]["selected3_responses"]
 assert rank(M)==1 and all(x==0 for x in M[0])
 assert M[2]==[Q(5,2)*x for x in M[1]]
 branches[sign]={"full_nine_channel_three_row_rank":1,"row0_to2_zero":True,"row0_to386_over_296":"5/2"}
receipt={"schema":"p06-grade10-corrected3-h8-q2-primal-independent-v1","passed":True,
 "scope":"Independent primitive q2 formal-to-N8 split and split-to-unit pair-factorized primal two-rotor reconstruction, direct Clifford monomial right-Q input0 and complete PBW reverse for outputs2/296/386. Together with independently audited six dressed channels, full nine-channel three-row projection has rank1 on corrected joint3 both signs, due exact primitive-dressed cancellation. Ambient h7 correction and all other h8 target rows remain open.",
 "outputs":outputs,"primitive_columns":stats,"full_nine_source_rows":full,"branches":branches,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
