#!/usr/bin/env python3
"""Independent exact shared-old-block first-jet commutant join."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"common_join_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
paths=[D/"common_join_v1.json",D/"receipt.json",D/"independent_v1.json",
 ROOT/"results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_v1.json",
 ROOT/"results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_independent_v1.json"]
joint,form23,form23ind,form1,form1ind=[json.loads(p.read_text()) for p in paths]
assert all(x["passed"] for x in (joint,form23,form23ind,form1,form1ind))
assert form23ind["producer_sha256"]==sha(paths[1])
assert form1ind["producer_sha256"]==sha(paths[3])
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
def embed(row,k):
 result=[Q(0)]*14
 result[0:2]=[Q(x) for x in row[:2]]
 result[2+4*k:6+4*k]=[Q(x) for x in row[2:]]
 return result
x=[];y=[]
for k,block in enumerate([form1]+form23["blocks"]):
 xrows=[e["row"] for e in block["X_independent_rows"]]
 yrows=[e["row"] for e in block["Y_new_independent_rows"]] if k==0 else [block["Y_first_independent_row"]["six_variable_row"]]
 assert len(xrows)==4 and len(yrows)==1
 assert rank([[Q(z) for z in r] for r in xrows])==4
 x.extend(embed(r,k) for r in xrows)
 y.extend(embed(r,k) for r in yrows)
identity=[Q(x) for x in joint["identity_kernel_vector"]]
assert len(identity)==14 and all(sum(a*b for a,b in zip(r,identity))==0 for r in x+y)
assert rank(x)==joint["X_exact_rank"]==12
assert rank(x+y[:1])==rank(x+y)==joint["XY_exact_rank"]==13
assert joint["kernel_dimension"]==1
receipt={"schema":"direct-p04-form123-common-join-independent-v1","passed":True,
 "scope":"Independent rational shared-old-block embedding of four audited constant X pivot rows and one first-jet Y witness per repeated form11/55/165 block. X rank12, X plus first Y rank13, identity annihilates all, so the frozen scalar-old-action three-subdiagram zero-momentum commutant is scalar. No enlarged arrows, gauge quotient, closure or irreducibility claim.",
 "unknowns":14,"X_rank":12,"XY_rank":13,"identity_kernel_dimension":1,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in paths}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
