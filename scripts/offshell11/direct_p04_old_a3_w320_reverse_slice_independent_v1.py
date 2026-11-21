#!/usr/bin/env python3
"""Independent inherited BF/P320/Y reverse-cross slice audit."""
from fractions import Fraction as Q
from hashlib import sha256
import itertools
import json
import mmap
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PROD=BASE/"old_a3_w320_reverse_slice_v1.json"
LAYOUT=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OUT=BASE/"old_a3_w320_reverse_slice_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
prod=json.loads(PROD.read_text());assert prod["passed"]
layout=json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
source=ROOT/layout["path"];assert sha(source)==layout["sha256"]
offset=next(row["offset"] for row in layout["arrays"] if row["name"]=="BF")
solution=json.loads(SOLUTION.read_text());assert solution["passed"]
coef=[[Q(x) for x in row] for row in next(x for x in solution["per_irrep"] if x["irrep"]=="form1")["coefficient_matrix"]]
assert len(coef)==2 and all(len(row)==6 for row in coef)
gamma,_=form.gamma_data();eta=[-1]+[1]*10
def act(axes,s):
 t=s;z=1
 for a in reversed(axes):t,w=gamma[a][t];z*=w
 return t,z
def y(copy,j):
 out=[[Q(0) for _ in range(32)] for _ in range(11)]
 for u in range(11):
  for k,order in enumerate(itertools.permutations("Apu")):
   t,z=act([{"A":j,"p":0,"u":u}[x] for x in order],0)
   out[u][t]+=coef[copy][k]*eta[u]*eta[j]*z
 return out
def project(y):
 trace=[Q(0) for _ in range(32)]
 for u in range(11):
  for s,z in enumerate(y[u]):
   if z:t,w=gamma[u][s];trace[t]+=w*z
 answer=[[z for z in row] for row in y]
 for u in range(11):
  for s,z in enumerate(trace):
   if z:t,w=gamma[u][s];answer[u][t]-=Q(eta[u]*w,11)*z
 return answer
triples=list(itertools.combinations(range(11),3))
rows=[]
with source.open("rb") as f:
 with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
  words=memoryview(mem)[offset:].cast("i")
  try:
   for cp in range(2):
    for j in range(11):
     Y=y(cp,j);Z=project(Y)
     for ti,triple in enumerate(triples):
      if triple[0]==0:continue
      b=66+ti;old=new=Q(0)
      for u in range(11):
       for s in range(32):
        v=int(words[b*352+u*32+s])
        if v:old+=v*Y[u][s];new+=v*Z[u][s]
      rows.append((cp,j,b,list(triple),old,new))
  finally:words.release()
assert len(rows)==2640
zero=next(r for r in rows if r[4]==0 and r[5])
nonzero=next(r for r in rows if r[4])
counts={"old_nonzero":sum(bool(r[4]) for r in rows),
        "projected_nonzero":sum(bool(r[5]) for r in rows),
        "old_zero_projected_nonzero":sum(r[4]==0 and r[5]!=0 for r in rows)}
assert counts==prod["counts"]=={"old_nonzero":56,"projected_nonzero":112,"old_zero_projected_nonzero":56}
assert [str(x) for x in zero]==prod["first_old_zero_projected_nonzero"]
assert [str(x) for x in nonzero]==prod["first_old_nonzero"]
minor=zero[4]*nonzero[5]-zero[5]*nonzero[4]
assert minor==Q(-977589,6655)==Q(prod["two_row_minor"])
result={"schema":"direct-p04-old-a3-w320-reverse-slice-independent-v1","passed":True,
 "scope":"Independent pinned-gamma six-order Y and rational P320 projection, full legacy BF contraction on both form1 copies, all11 axes and120 spatial A3 rows at charge0. A 2x2 minor rules out a single scalar multiple for the inherited BF/P320/Y return ansatz only. Other return Clebsch maps, channels and gauge quotient remain open.",
 "checked_cells":len(rows),"counts":counts,"first_old_zero_projected_nonzero":[str(x) for x in zero],
 "first_old_nonzero":[str(x) for x in nonzero],"two_row_minor":str(minor),
 "mutation":{"projected_first_row_delta":1,"minor_delta":str(-nonzero[4])},
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (PROD,SOLUTION,LAYOUT,source,form.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
