#!/usr/bin/env python3
"""Independent pinned-gamma full X/Y 11-variable old-A3 three-copy commutant."""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,permutations
import json
from pathlib import Path

from certify_charge_channel_basis import permutation,product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"old_a3_threecopy_commutant_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=D/"old_a3_threecopy_commutant_v1.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
bf_path=D/"old_a3_bf_form165_bridge_independent_v1.json"
fb_path=D/"old_a3_fb_form165_return_independent_v1.json"
bf=json.loads(bf_path.read_text());fb=json.loads(fb_path.read_text())
assert bf["passed"] and fb["passed"]
sol_path=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
solution=json.loads(sol_path.read_text());assert sha(sol_path)==producer["aux_solution_sha256"]
gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
raw=gamma_path.read_bytes();off=8+2*1024*8
gamma=[permutation(raw[off+1024*i:off+1024*(i+1)]) for i in range(11)]
charge=permutation(raw[off+11*1024:off+12*1024])
eta=[-1]+[1]*10
ident=[(i,1) for i in range(32)]
triples=list(combinations(range(11),3));tri_index={t:i for i,t in enumerate(triples)}
orders=list(permutations("Apu"))
old=[Q(x,24) for x in (-4,-1,3,1,1,0)]
aux=[[Q(x) for x in row] for row in next(b for b in solution["per_irrep"] if b["irrep"]=="form3")["coefficient_matrix"]]
coeff=[old]+aux
identity=[Q(1),Q(1)]+[Q(int(r==c)) for r in range(3) for c in range(3)]

def add(d,k,z):
 z=d.get(k,0)+z
 if z:d[k]=z
 else:d.pop(k,None)
def word(axes):
 z=ident
 for a in axes:z=product(z,gamma[a])
 return z
def trace(v,s):
 mid,sg=gamma[v][s]
 return {(u,gamma[u][mid][0]):Q(eta[u]*sg*gamma[u][mid][1],11) for u in range(11)}
def insert(pivots,row):
 row=[Q(x) for x in row]
 for p in sorted(pivots):
  if row[p]:
   z=row[p];row=[a-z*b for a,b in zip(row,pivots[p])]
 p=next((i for i,z in enumerate(row) if z),None)
 if p is None:return False
 z=row[p];pivots[p]=[x/z for x in row]
 return True

xword={}
for v in range(11):
 for j,tri in enumerate(triples):
  if v in tri:
   rem=tuple(a for a in tri if a!=v)
   xword[v,j]=(0,product(charge,word(rem)),eta[v]*(-1 if tri.index(v)&1 else 1))
  else:xword[v,j]=(1,product(charge,word((v,)+tri)),1)
def x(v,s):
 out=[{}, {}, {}]
 for j in range(165):
  cp,action,factor=xword[v,j]
  beta,sg=action[s];value=factor*sg
  if cp==0:
   out[0][j,beta]=value;out[1][j,beta]=value
  else:out[2][j,beta]=value
 return out
xcache={(v,s):x(v,s) for v in range(11) for s in range(32)}
bx={};xcount=0;xfirst=[]
for v in range(11):
 for s in range(32):
  base=xcache[v,s]
  tr=[{}, {}, {}]
  for (u,t),z in trace(v,s).items():
   for r in range(3):
    for cell,value in xcache[u,t][r].items():add(tr[r],cell,z*value)
  union=set().union(*base,*tr)
  for r in range(3):
   for cell in sorted(union):
    row=[Q(0)]*11
    row[0]=-tr[r].get(cell,0)
    row[1]=tr[r].get(cell,0)-base[r].get(cell,0)
    for c in range(3):row[2+3*r+c]=base[c].get(cell,0)
    if any(row):
     xcount+=1
     assert sum(a*b for a,b in zip(row,identity))==0
     if insert(bx,row):xfirst.append({"input":[v,s],"output":[r,*cell],"row":[str(z) for z in row]})
assert xcount==producer["X_nonzero_equation_count"]==174240
assert len(bx)==producer["X_rank"]==6
assert xfirst==producer["X_pivot_rows"]

by={p:list(row) for p,row in bx.items()};ycount=0;yfirst=[]
for j,tri in enumerate(triples):
 metric=eta[tri[0]]*eta[tri[1]]*eta[tri[2]]
 A=word(tri)
 actions={}
 for u in range(11):
  words={"A":A,"p":gamma[0],"u":gamma[u]}
  temp=[]
  for order in orders:
   action=ident
   for letter in order:action=product(action,words[letter])
   temp.append(action)
  actions[u]=temp
 for alpha in range(32):
  ys=[{}, {}, {}]
  for u in range(11):
   vals=defaultdict(lambda:[Q(0),Q(0),Q(0)])
   for k,action in enumerate(actions[u]):
    spin,sg=action[alpha]
    factor=eta[u]*metric*sg
    for r in range(3):vals[spin][r]+=coeff[r][k]*factor
   for spin,row in vals.items():
    for r,z in enumerate(row):
     if z:ys[r][u,spin]=z*(-metric if r==0 else 1)
  traces=[{}, {}, {}]
  for r in range(3):
   for cell,z in ys[r].items():
    for target,value in trace(*cell).items():add(traces[r],target,z*value)
  for r in range(3):
   for cell in sorted(set(traces[r])|set(ys[0])|set(ys[1])|set(ys[2])):
    row=[Q(0)]*11
    row[0]=traces[r].get(cell,0)
    row[1]=ys[r].get(cell,0)-traces[r].get(cell,0)
    for c in range(3):row[2+3*c+r]=-ys[c].get(cell,0)
    if any(row):
     ycount+=1
     assert sum(a*b for a,b in zip(row,identity))==0
     if insert(by,row):yfirst.append({"input":[r,j,alpha],"output":list(cell),"row":[str(z) for z in row]})
assert ycount==producer["Y_nonzero_equation_count"]==174240
assert len(by)==producer["XY_rank"]==10
assert yfirst==producer["new_Y_pivot_rows"]
assert len(yfirst)==4 and producer["XY_kernel_basis"]==[[str(z) for z in identity]]
receipt={"schema":"direct-p04-old-a3-threecopy-commutant-independent-v1","passed":True,
 "scope":"Independent pinned-gamma and exact old-B-raised coordinate replay of all174,240 nonzero constant X and all174,240 first-return Y equations for old A3 plus two repeated form165 copies. Rational ranks6-to10 on eleven unknowns, identity-only kernel, BF/FB interface normalization and mutation bound. Frozen three-copy p=e0 diagram only; no gauge descent, other old bosons, new fermions, closure or full irreducibility.",
 "variables":11,"X_equations":xcount,"Y_equations":ycount,"X_rank":len(bx),"XY_rank":len(by),
 "X_pivot_rows":xfirst,"new_Y_pivot_rows":yfirst,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (producer_path,bf_path,fb_path,sol_path,gamma_path)}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
