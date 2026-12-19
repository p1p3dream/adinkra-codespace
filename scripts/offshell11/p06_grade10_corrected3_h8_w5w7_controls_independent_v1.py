#!/usr/bin/env python3
"""Unrestricted physical W5/W7 controls for three h8 literal rows."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.argv=[sys.argv[0],"1"]
import p06_grade10_corrected3_h8_three_rows_ambient_independent_v1 as ambient
from p06_grade10_h12_h11_lower_controls_independent_v1 import direct
from p06_selector_n6_radial_wedge_independent_audit import wedge
from p06_selector_n1_128_live_total768_unit_rows import inverse_phys
from p06_selector_split_to_unit_fock_adapter import load_h, ROTOR
from p06_selector_split_to_unit_physical_adapter_audit import physical_basis
from vector_grade14_transverse_scalar_coordinate_charge_dual import read_join, JOIN

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-w5w7-controls-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
ambient_path=P06/"actual-image-curvature-fourform-grade10-corrected3-h8-three-rows-n1-ambient-independent-v1.json"
receipt=json.loads(ambient_path.read_text());assert receipt["passed"]
rev={tuple(map(int,k.split("-"))):dict(v) for k,v in receipt["pbw_reverse"].items()}
rotor=load_h();_,join=read_join();inverses={i:inverse_phys(i,rotor) for i in (0,1)}
cases=[
(0,296,(0,1,2,13,14),2,52,Q(165,2)),
(1,3,(0,1,2,14,15),0,9,Q(145)),
(1,282,(0,1,2,13,14),11,28,Q(-165)),
(0,296,(0,1,2,3,12,13,14),2,52,Q(165,2)),
(1,3,(0,1,2,3,12,14,15),0,9,Q(-145)),
(1,282,(0,1,2,3,12,13,14),11,28,Q(-165)),
]
checks=[]
for inp,out,word,L,R,expected in cases:
 inverse=inverses[inp]
 for radical in {r for _,r in inverse}:
  assert dict(ambient.wick(word,radical))==dict(wedge(word,radical))==direct(word,radical)
 total=[Q(0),Q(0)];hits=0
 for (active,radical),coef in inverse.items():
  right=join[R].get(active^255)
  if right is None:continue
  sign=(-1 if (active&0xaa).bit_count()&1 else 1)*(-1 if active.bit_count()&1 else 1)
  for moved,step in ambient.wick(word,radical):
   for left_active,left in join[L].items():
    unit=physical_basis(left_active,moved,rotor)
    factor=sum(v*unit.get(m,0) for m,v in rev[(inp,out)].items())
    if factor:
     z=ambient.mul(right,left)
     total[0]+=coef*sign*step*factor*z[0]
     total[1]+=coef*sign*step*factor*z[1]
     hits+=1
 assert total==[expected,Q(0)] and hits==1
 checks.append({"input":inp,"output":out,"word":list(word),"left":L,"right":R,
                "response":[str(x) for x in total],"one_record_doubling_delta":[str(x) for x in total],
                "participating_record_count":hits,"direct_wedge_checks":len({r for _,r in inverse})})
result={"schema":"p06-grade10-corrected3-h8-w5w7-controls-independent-v1","passed":True,
 "scope":"Six unrestricted physical W5/W7 positive controls, one per row and degree. Direct Chevalley/wedge agreement, full PBW reverse and one-record coefficient-doubling mutation. These tensors are outside the raw type768 target-weight basis; N1/N3 controls separately sealed.",
 "controls":checks,"input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (ambient_path,JOIN,ROTOR)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
