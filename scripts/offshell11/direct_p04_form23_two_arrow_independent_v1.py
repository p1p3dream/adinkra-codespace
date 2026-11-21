#!/usr/bin/env python3
"""Independent pinned-gamma X and first-jet Y replay for form55/165."""
from __future__ import annotations
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import json

from certify_charge_channel_basis import permutation, product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()

producer_path=D/"receipt.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
source_path=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
solution=json.loads(source_path.read_text());assert sha(source_path)==producer["source_sha256"]
gamma_path=ROOT/"docs/11d-offshell-work/P00/fixtures/H1760MJ1.bin"
if not gamma_path.exists():
 gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
blob=gamma_path.read_bytes();off=8+2*1024*8
gamma=[permutation(blob[off+1024*i:off+1024*(i+1)]) for i in range(11)]
charge=permutation(blob[off+11*1024:off+12*1024])
eta=[-1]+[1]*10
ident=[(i,1) for i in range(32)]

def add(d,k,z):
 z=d.get(k,0)+z
 if z:d[k]=z
 else:d.pop(k,None)

def word(axes):
 out=ident
 for a in axes:out=product(out,gamma[a])
 return out

def trace(v,s):
 mid,sg=gamma[v][s]
 return {(u,gamma[u][mid][0]):Q(eta[u]*sg*gamma[u][mid][1],11) for u in range(11)}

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

def run(k,block):
 triples=list(combinations(range(11),k))
 index={axes:j for j,axes in enumerate(triples)}
 P=((Q(k,11),Q(-k,11)),(Q(k-11,11),Q(11-k,11)))
 assert [[str(x) for x in row] for row in P]==block["P_A_trace"]
 assert all(sum(P[i][a]*P[a][j] for a in (0,1))==P[i][j] for i in (0,1) for j in (0,1))
 A=[[Q(x) for x in row] for row in next(b for b in solution["per_irrep"] if b["irrep"]==f"form{k}")["coefficient_matrix"]]
 cache={}
 def x(v,s):
  out={}
  for axes,j in index.items():
   if v in axes:
    pos=axes.index(v)
    rem=axes[:pos]+axes[pos+1:]
    beta,sg=product(charge,word(rem))[s]
    add(out,(0,j,beta),eta[v]*(-1 if pos%2 else 1)*sg)
   else:
    beta,sg=product(charge,word((v,)+axes))[s]
    add(out,(1,j,beta),sg)
  return out
 def cached_x(v,s):
  if (v,s) not in cache:cache[v,s]=x(v,s)
  return cache[v,s]
 xcheck=0;rows=[]
 for v in range(11):
  for s in range(32):
   base=cached_x(v,s)
   xp={}
   for (u,t),z in trace(v,s).items():
    for cell,value in cached_x(u,t).items():add(xp,cell,z*value)
   pa={}
   for (copy,j,beta),z in base.items():
    for out in (0,1):add(pa,(out,j,beta),P[out][copy]*z)
   assert xp==pa
   xcheck+=len(set(xp)|set(pa))
   for cell in sorted(set(xp)|set(pa)):
    out,j,beta=cell
    x0=base.get((0,j,beta),0);x1=base.get((1,j,beta),0)
    old=xp.get(cell,0);new=base.get(cell,0)
    row=[-old,old-new,0,0,0,0]
    row[2+2*out]=x0;row[3+2*out]=x1
    if any(row):rows.append(row)
 assert xcheck==block["all_X_intertwining_checked_cells"]
 assert rank(rows)==block["X_exact_rank"]==4
 assert all(sum(x*y for x,y in zip(row,(1,1,1,0,0,1)))==0 for row in rows)
 split=(1,0,P[0][0],P[0][1],P[1][0],P[1][1])
 assert all(sum(x*y for x,y in zip(row,split))==0 for row in rows)

 w=block["Y_first_independent_row"]
 axes=tuple(w["input_form_axes"]);alpha=w["charge"];cp=w["copy"]
 assert len(axes)==k
 j=index[axes]
 axes_factor=1
 for axis in axes:axes_factor*=eta[axis]
 def y(copy):
  result={}
  for u in range(11):
   for s in range(32):
    value=Q(0)
    for coefficient,order in zip(A[copy],permutations("Apu")):
     words={"A":word(axes),"p":gamma[0],"u":gamma[u]}
     action=ident
     for letter in order:action=product(action,words[letter])
     target,sg=action[alpha]
     if target==s:value+=coefficient*eta[u]*axes_factor*sg
    if value:result[u,s]=value
  return result
 ys=[y(0),y(1)]
 left={}
 for cell,z in ys[cp].items():
  for target,value in trace(*cell).items():add(left,target,z*value)
 right={}
 for inp in (0,1):
  for cell,z in ys[inp].items():add(right,cell,P[inp][cp]*z)
 output=(w["output_vector"],w["output_spinor"])
 delta=left.get(output,0)-right.get(output,0)
 assert delta==Q(w["difference"]) and delta!=0
 assert left.get(output,0)==Q(w["P32Y"]) and right.get(output,0)==Q(w["YPA"])
 yrow=[left.get(output,0),ys[cp].get(output,0)-left.get(output,0),0,0,0,0]
 yrow[2+cp]-=ys[0].get(output,0);yrow[4+cp]-=ys[1].get(output,0)
 assert [str(x) for x in yrow]==w["six_variable_row"]
 assert rank(rows+[yrow])==block["XY_exact_rank"]==5
 return {"form_degree":k,"exterior_dimension":len(triples),"X_checked_cells":xcheck,
         "X_rank":4,"XY_rank":5,"Y_first_witness":w,"X_rows":rows,"Y_row":yrow}

internal=[run(block["form_rank"],block) for block in producer["blocks"]]
assert [x["form_degree"] for x in internal]==[2,3]
xgate_path=ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/independent_v1.json"
xgate=json.loads(xgate_path.read_text())
assert xgate["passed"]
receipt={"schema":"direct-p04-form23-two-arrow-independent-v1","passed":True,
 "scope":"Independent pinned-gamma reconstruction of complete constant X intertwining on all352 old basis inputs for repeated form55 and form165, exact X-only rank4 for each, direct first-jet Y witness and rank5 for each. Source isotypic surjectivity is separately bound. Frozen two-arrow/scalar-old-action category only; no gauge-quotient, altered-arrow, full-closure or irreducibility conclusion.",
 "blocks":[{key:value for key,value in item.items() if key not in ("X_rows","Y_row")} for item in internal],
 "producer_sha256":sha(producer_path),"source_sha256":sha(source_path),
 "gamma_sha256":sha(gamma_path),"constant_X_independent_sha256":sha(xgate_path)}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT),[(x["X_checked_cells"],x["X_rank"],x["XY_rank"]) for x in internal])
