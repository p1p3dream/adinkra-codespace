#!/usr/bin/env python3
"""Independent form3 copy0 old gauge chain and copy1 quotient check."""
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
CHAIN=BASE/"form3_old_a3_gauge_chain_v1.json"
COPY1=BASE/"form3_copy1_old_gauge_quotient_v1.json"
LAYOUT=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
GAUGE=ROOT/"docs/11d-offshell-work/P00/gauge-normalization.md"
OUT=BASE/"form3_gauge_chain_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
chain=json.loads(CHAIN.read_text());copy1=json.loads(COPY1.read_text())
assert chain["passed"] and copy1["passed"]
layout=json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
source=ROOT/layout["path"];assert sha(source)==layout["sha256"]
gamma,C=form.gamma_data();eta=[-1]+[1]*10
def cg(axes,s):
 t=s;z=1
 for a in reversed(axes):t,w=gamma[a][t];z*=w
 t,w=C[t];return t,z*w
triples=list(itertools.combinations(range(11),3));assert len(triples)==165
form.RANK=3;form.TRIPLES=triples
total=nonzero=bad_old=bad_aux=0;first=None
with source.open("rb") as f:
 with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
  words=memoryview(mem)[32:32+4*32*231*352].cast("i")
  try:
   for v in range(11):
    for s in range(32):
     for j,tri in enumerate(triples):
      metric=eta[tri[0]]*eta[tri[1]]*eta[tri[2]]
      if v in tri:
       pos=tri.index(v);rest=tuple(a for a in tri if a!=v)
       beta,z=cg(rest,s)
       old=(-1 if pos&1 else 1)*(-eta[rest[0]]*eta[rest[1]])*z
       auxiliary=eta[v]*(-1 if pos&1 else 1)*z
      else:beta=-1;old=auxiliary=0
      for b in range(32):
       raw=int(words[(b*231+66+j)*352+v*32+s])
       expected=old if b==beta else 0
       aux=auxiliary if b==beta else 0
       total+=1;nonzero+=bool(raw)
       bad_old+=raw!=expected;bad_aux+=aux!=-metric*expected
       if raw and first is None:first=[v,s,j,list(tri),b,raw,aux,expected]
  finally:words.release()
assert total==1858560 and nonzero==15840 and bad_old==bad_aux==0
assert first==chain["first_nonzero"]
# The second form3 source copy at e0 is C Gamma_0 Gamma_a Gamma_b Gamma_c
# on each of the 120 spatial triples.  Distinct rows are orthogonal.
spatial=[];bad=0;cells=0
actual_by_spin=[]
for s in range(32):
 row={}
 for j,b,z in form.source_coefficients(C,gamma,1,0,s):row[j,b]=row.get((j,b),0)+z
 actual_by_spin.append(row)
for j,tri in enumerate(triples):
 if 0 in tri:continue
 row={}
 for s in range(32):
  beta,z=cg((0,)+tri,s);row[beta,s]=z
  for b in range(32):
   cells+=1;bad+=actual_by_spin[s].get((j,b),0)!=(z if b==beta else 0)
 spatial.append((j,tri,row))
assert len(spatial)==120 and cells==122880 and bad==0
assert all(sum(z*z for z in row.values())==32 for _,_,row in spatial)
assert all(sum(z*other.get(key,0) for key,z in row.items())==0
           for i,(_,_,row) in enumerate(spatial) for _,_,other in spatial[i+1:])
support=[j for j,tri in enumerate(triples) if 0 in tri]
assert len(support)==45 and all(j not in support for j,_,_ in spatial)
first2=spatial[0];item=next(iter(first2[2].items()))
assert [first2[0],list(first2[1]),list(item[0]),item[1]]==copy1["copy1_first_nonzero"]
result={"schema":"direct-p04-form3-gauge-chain-independent-v1","passed":True,
 "scope":"Independent pinned-gamma and archived BF replay of all1,858,560 old A3 gauge-chain cells for form3 copy0, plus all122,880 copy1 spatial cells and exact Gram32I rank120 disjoint from the inherited 45-row p wedge Lambda2 image at e0. This calls for an enlarged auxiliary gauge map for copy1; it does not prove impossibility of one or full closure.",
 "copy0_checked_cells":total,"copy0_nonzero_cells":nonzero,"copy0_mismatches":[bad_old,bad_aux],
 "copy1_checked_cells":cells,"copy1_spatial_rank":120,"copy1_gram_diagonal":32,
 "old_twoform_gauge_support_rank":45,"first_copy0":first,
 "first_copy1":[first2[0],list(first2[1]),list(item[0]),item[1]],
 "mutation":{"old_BF_delta":1,"old_gauge_mismatch_count":1,"copy1_first_gram_diagonal_delta":-1},
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (CHAIN,COPY1,LAYOUT,GAUGE,source,form.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
