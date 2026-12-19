#!/usr/bin/env python3
"""Independent old-A3 W320 gauge-null and form1 cross compatibility."""
from collections import defaultdict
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
GAUGE=BASE/"old_a3_w320_gauge_null_v1.json"
CROSS=BASE/"old_a3_w320_form1_cross_v1.json"
LAYOUT=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
OUT=BASE/"old_a3_w320_gauge_cross_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
gauge=json.loads(GAUGE.read_text());cross=json.loads(CROSS.read_text())
assert gauge["passed"] and cross["passed"]
layout=json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
source=ROOT/layout["path"];assert sha(source)==layout["sha256"]
gamma,charge=form.gamma_data();eta=[-1]+[1]*10
def action(axes,spin):
 t=spin;z=1
 for axis in reversed(axes):t,w=gamma[axis][t];z*=w
 return t,z
def projected(triple,spin,k):
 raw=defaultdict(int)
 for perm in itertools.permutations(triple):
  parity=(-1 if sum(perm[i]>perm[j] for i in range(3) for j in range(i+1,3))%2 else 1)
  if k==0: u=0;word=perm
  else:
   u,a,b=perm;word=(a,b,0) if k==1 else (a,0,b)
  target,z=action(word,spin);raw[u,target]+=parity*z
 trace=defaultdict(int)
 for (u,s),v in raw.items():
  t,z=gamma[u][s];trace[t]+=z*v
 incl=defaultdict(int)
 for s,v in trace.items():
  for u in range(11):
   t,z=gamma[u][s];incl[u,t]+=eta[u]*z*v
 return [11*raw[u,s]-incl[u,s] for u in range(11) for s in range(32)]
triples=list(itertools.combinations(range(11),3))
gauge_triples=[t for t in triples if t[0]==0]
spatial=[(66+j,t) for j,t in enumerate(triples) if t[0]>0]
assert len(gauge_triples)==45 and len(spatial)==120
checked=active=0;two=[]
for triple in gauge_triples:
 for spin in range(32):
  maps=[projected(triple,spin,k) for k in range(3)]
  for c in range(352):
   vals=[m[c] for m in maps]
   checked+=1;active+=bool(any(vals))
   assert vals[0]+3*vals[2]==0
   if triple==(0,1,2) and spin==0 and c in (14,46):two.append([list(triple),spin,c,vals])
assert checked==506880 and active==15840 and two==gauge["two_row_witness"]
assert two[0][3][0]*two[1][3][1]-two[0][3][1]*two[1][3][0]==1056
inv={beta:(s,z) for s,(beta,z) in enumerate(charge)}
ratios=[Q(-1,6),Q(1,6),Q(-1,6)]
with source.open("rb") as f:
 with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
  words=memoryview(mem)[10407968:].cast("i")
  count=nz=0;first=None
  try:
   for b,triple in spatial:
    maps=[[projected(triple,spin,k) for k in range(3)] for spin in range(32)]
    for alpha in range(32):
     sa,za=inv[alpha]
     for beta in range(alpha,32):
      sb,zb=inv[beta]
      for u in range(1,11):
       ia=(beta*352+u*32+sa)*231+b
       ib=(alpha*352+u*32+sb)*231+b
       old=za*int(words[ia])+zb*int(words[ib])
       new=[za*maps[beta][k][32*u+sa]+zb*maps[alpha][k][32*u+sb] for k in range(3)]
       count+=1;nz+=bool(old)
       if old and first is None:first=[alpha,beta,u,b,list(triple),old,new]
       for k in range(3):assert Q(old)==ratios[k]*new[k]
       assert Q(old,1)==Q(-1,24)*(new[0]+3*new[2])
  finally:words.release()
assert count==633600 and nz==14336 and first==cross["first_nonzero"]
assert gauge["cross_old_sixFB_to_11P320_gauge_null_ratio"]=="-1/24"
result={"schema":"direct-p04-old-a3-w320-gauge-cross-independent-v1","passed":True,
 "scope":"Independent pinned-gamma three-Clebsch construction with direct 11P320 projection. All506,880 old p=e0 wedge-Lambda2 gauge source coordinates have unique kernel U0+3U2, rank2/minor1056; all633,600 old A3-to-form1 transverse cross cells match that same kernel source at ratio -1/24. This is a source-level gauge-factorization and one restricted cross-block match only. Return arrow, other auxiliary copies, A-A closure and full gauge graph remain open.",
 "gauge_source_cells":checked,"gauge_active_rows":active,"gauge_minor":1056,
 "cross_cells":count,"cross_nonzero_old_cells":nz,"cross_ratio":"-1/24",
 "first_cross":first,"mutation":{"gauge_U2_delta":1,"gauge_combination_delta":3,
                         "cross_old_delta":1,"ratio_failure":True},
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (GAUGE,CROSS,LAYOUT,source,form.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
