#!/usr/bin/env python3
"""Independent pinned old-A3 to form1 transverse cross-block audit."""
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
PROD=BASE/"old_a3_form1_cross_remnant_v1.json"
ARCH=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/old_boson_cross_gate.json"
MIX=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_mixed_gauge.json"
LAYOUT=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
OUT=BASE/"old_a3_form1_cross_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
p=json.loads(PROD.read_text());arch=json.loads(ARCH.read_text());mix=json.loads(MIX.read_text())
assert p["passed"] and arch["passed"] and mix["passed"]
assert mix["W32_metric_maps"]==["(tr h) Gamma(p) epsilon","Gamma(h dot p) epsilon"]
layout=json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
source=ROOT/layout["path"];assert sha(source)==layout["sha256"]
_,charge=form.gamma_data();inv={beta:(s,z) for s,(beta,z) in enumerate(charge)}
triples=list(itertools.combinations(range(11),3))
spatial=[66+j for j,t in enumerate(triples) if t[0]>0]
assert len(spatial)==120
rows=[];first=None;count=nz=0
with source.open("rb") as f:
 with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm:
  words=memoryview(mm)[10407968:].cast("i")
  try:
   for alpha in range(32):
    sa,za=inv[alpha]
    for beta in range(alpha,32):
     sb,zb=inv[beta]
     for u in range(1,11):
      row=[]
      for b in spatial:
       ia=(beta*352+u*32+sa)*231+b
       ib=(alpha*352+u*32+sb)*231+b
       value=za*int(words[ia])+zb*int(words[ib])
       count+=1;nz+=bool(value)
       if value and first is None:first=[alpha,beta,u,b,list(triples[b-66]),value]
       row.append(value)
      if alpha==beta==0:rows.append(row)
  finally:words.release()
assert count==633600 and nz==14336
assert [str(x) for x in first]==p["first_nonzero"]
assert len(rows)==10
def rank(a):
 piv={}
 for orig in a:
  row=[Q(x) for x in orig]
  for col,b in sorted(piv.items()):
   if row[col]:z=row[col];row=[x-z*y for x,y in zip(row,b)]
  col=next((i for i,x in enumerate(row) if x),None)
  if col is not None:z=row[col];piv[col]=[x/z for x in row]
 return len(piv)
assert rank(rows)==8
selected_rows=[u-1 for u in p["first_pair_independent_output_rows"]]
selected_cols=[spatial.index(b) for b in p["first_pair_pivot_A3_indices"]]
minor=[[Q(rows[i][j]) for j in selected_cols] for i in selected_rows]
def det(a):
 a=[row[:] for row in a];n=len(a);d=Q(1)
 for k in range(n):
  i=next(i for i in range(k,n) if a[i][k]);a[k],a[i]=a[i],a[k]
  if i!=k:d=-d
  z=a[k][k];d*=z
  for i in range(k+1,n):
   q=a[i][k]/z
   for j in range(k+1,n):a[i][j]-=q*a[k][j]
   a[i][k]=0
 return d
delta=det(minor);assert delta==Q(256)==Q(p["first_pair_minor"])
result={"schema":"direct-p04-old-a3-form1-cross-independent-v1","passed":True,
 "scope":"Independent full633600-cell old spatial A3 to transverse auxiliary form1 X0 cross audit at e0, exact 10x120 equal-charge rank8 and determinant256. Displayed new-fermion correction has only metric-source maps, so it cannot cancel this A3 block in that restricted trial. Changed old law, new A3-sourced fermions, enlarged gauge quotient and full closure remain open.",
 "checked_cells":count,"nonzero_cells":nz,"first_nonzero":first,
 "pair0_rank":8,"eight_by_eight_minor":str(delta),
 "mutation":{"cell":first[:5],"numerator_delta":1,"first_witness_changes":True},
 "input_sha256":{str(q.relative_to(ROOT)):sha(q) for q in (PROD,ARCH,MIX,LAYOUT,source,form.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
