#!/usr/bin/env python3
"""Independent four-cell metric return and exact two-arrow rank audit."""
from fractions import Fraction as Q
from hashlib import sha256
import itertools
import json
import mmap
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as scalar
import p04_aux65_composition_screen as hook

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PROD=BASE/"old_metric_two_arrow_commutant_v1.json"
BF=BASE/"old_metric_bf_scalar_hook_bridge_v1.json"
SOLUTION=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
OUT=BASE/"old_metric_two_arrow_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
prod=json.loads(PROD.read_text());bridge=json.loads(BF.read_text())
assert prod["passed"] and bridge["passed"] and prod["old_metric_bf_bridge_sha256"]==sha(BF)
layout=json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
source=ROOT/layout["path"];assert sha(source)==layout["sha256"] and sys.byteorder=="little"
gamma,_=scalar.gamma_data();assert sha(scalar.SOURCE)==prod["gamma_source_sha256"]
coeff={v["irrep"]:v for v in json.loads(SOLUTION.read_text())["per_irrep"]}
cs=[Q(v) for v in coeff["form0"]["coefficient_matrix"][-1]]
ch=[Q(v) for v in coeff["hook1"]["coefficient_matrix"][0]]
assert len(cs)==6 and len(ch)==24
eta=[-1]+[1]*10
def action(axes,spin):
 target=spin;sign=1
 for axis in reversed(axes):
  target,value=gamma[axis][target];sign*=value
 return target,sign
def y_scalar(order,u,alpha,s):
 target,sign=action([0 if x=="p" else u for x in order if x!="A"],alpha)
 return eta[u]*sign if target==s else 0
def y_hook(order,a,b,u,alpha,s):
 axes={"a":a,"b":b,"p":0,"u":u}
 target,sign=action([axes[x] for x in order],alpha)
 return eta[u]*eta[a]*eta[b]*sign if target==s else 0
scalar_rows=[];hook_rows=[]
with source.open("rb") as f:
 with mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mem:
  words=memoryview(mem)[10407968:].cast("i")
  try:
   def raw(pair,alpha,u,s):
    return int(words[(alpha*352+u*32+s)*231+hook.PAIRS.index(pair)])
   for alpha,u,s in ((0,0,0),(0,1,0)):
    old=sum(Q(2*eta[a]*raw((a,a),alpha,u,s),66) for a in range(11))
    aux=sum(cs[k]*y_scalar(order,u,alpha,s) for k,order in enumerate(itertools.permutations("Apu")))
    scalar_rows.append([old,aux])
   for (a,b),alpha,u,s in ((((0,1),0,1,0),((1,2),0,1,31))):
    old=Q(eta[a]*eta[b]*raw((a,b),alpha,u,s),66)
    aux=sum(ch[k]*(y_hook(order,a,b,u,alpha,s)+y_hook(order,b,a,u,alpha,s))
            for k,order in enumerate(itertools.permutations("abpu")))
    hook_rows.append([old,aux])
  finally:words.release()
assert [[str(x) for x in row] for row in scalar_rows]==prod["scalar_return_matrix"]
assert [[str(x) for x in row] for row in hook_rows]==prod["hook_return_matrix"]
def det(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
assert det(scalar_rows)==Q(135,242)==Q(prod["scalar_return_determinant"])
assert det(hook_rows)==Q(-27,484)==Q(prod["hook_return_determinant"])
def rank(rows):
 piv={}
 for orig in rows:
  a=list(orig)
  for p,b in sorted(piv.items()):
   if a[p]:z=a[p];a=[v-z*w for v,w in zip(a,b)]
  p=next((i for i,x in enumerate(a) if x),None)
  if p is not None:z=a[p];piv[p]=[x/z for x in a]
 return len(piv)
def equations(cov):
 rows=[[Q(-1),Q(1),Q(1),Q(0),Q(0)],[Q(-1),Q(0),Q(0),Q(1),Q(1)]]
 for y0,y1 in cov:
  rows.extend(([y0,-y0,Q(0),-y1,Q(0)],[y1,Q(0),-y0,Q(0),-y1]))
 return rows
ident=[Q(1),Q(1),Q(0),Q(0),Q(1)]
ranks=[]
for cov in (scalar_rows,hook_rows):
 eq=equations(cov);assert all(sum(x*y for x,y in zip(row,ident))==0 for row in eq)
 ranks.append([rank(eq[:2]),rank(eq)])
assert ranks==[[2,4],[2,4]]==prod["X_to_XY_ranks"]
assert det([[hook_rows[0][0]+1,hook_rows[0][1]],hook_rows[1]])==Q(-378,121)
result={"schema":"direct-p04-old-metric-two-arrow-independent-v1","passed":True,
 "scope":"Independent pinned old return raw cells, six-order scalar and 24-order STF-hook auxiliary gamma products, metric coordinate normalization, exact X-only rank2 and X/Y rank4 for each five-variable block. Frozen p=e0 two-arrow diagram only; other fields, gauge quotient and closure open.",
 "scalar_return_matrix":[[str(x) for x in row] for row in scalar_rows],
 "hook_return_matrix":[[str(x) for x in row] for row in hook_rows],
 "scalar_determinant":str(det(scalar_rows)),"hook_determinant":str(det(hook_rows)),
 "ranks":ranks,"identity_kernel":[str(x) for x in ident],
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (PROD,BF,SOLUTION,LAYOUT,source,scalar.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
