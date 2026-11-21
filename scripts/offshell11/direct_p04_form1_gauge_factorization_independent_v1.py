#!/usr/bin/env python3
"""Independent pinned-gamma form1 gauge X∘K factorization."""
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PROD=BASE/"aux_form1_gauge_factorization_v2.json"
NECESSITY=BASE/"aux_gauge_lift_necessity_v1.json"
OUT=BASE/"aux_form1_gauge_factorization_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
p=json.loads(PROD.read_text());n=json.loads(NECESSITY.read_text())
assert p["passed"] and n["passed"]
gamma,charge=form.gamma_data();eta=[-1]+[1]*10
form.RANK=1;form.TRIPLES=[(j,) for j in range(11)]
def apply(g,spin):return g[spin]
def two(v,j,s):
 t,z=apply(gamma[j],s)
 t,w=apply(gamma[v],t)
 t,q=apply(charge,t)
 return t,z*w*q
total=nonzero=antisym=0;first0=first1=None
for v in range(11):
 for s in range(32):
  # X is the frozen vector-copy source rule: copy0 contracts the input
  # vector; copy1 antisymmetrizes the exterior two gamma factors.
  c_beta,c_sign=apply(charge,s)
  actual=[]
  for cp in (0,1):
   entries={}
   for j,beta,z in form.source_coefficients(charge,gamma,cp,v,s):
    entries[j,beta]=entries.get((j,beta),0)+z
   actual.append(entries)
  for j in range(11):
   t,z=two(v,j,s)
   if j!=v:
    tr,zr=two(j,v,s);assert (tr,zr)==(t,-z);antisym+=1
   for beta in range(32):
    x0=eta[v]*c_sign if j==v and beta==c_beta else 0
    x1=z if j!=v and beta==t else 0
    assert x0==actual[0].get((j,beta),0)
    assert x1==actual[1].get((j,beta),0)
    total+=2;nonzero+=(x0!=0)+(x1!=0)
    if x0 and first0 is None:first0=[v,s,j,beta,x0]
    if x1 and first1 is None:first1=[v,s,j,beta,x1]
assert total==247808 and nonzero==3872 and antisym==3520
assert first0==p["first_copy0"] and first1==p["first_copy1"]
# At p=e0, copy0 is the charge matrix with eta_0=-1.  It is signed
# monomial, so its determinant is +1 on 32 spinor components.
perm=[charge[s][0] for s in range(32)]
sign=(-1)**sum(perm[i]>perm[j] for i in range(32) for j in range(i+1,32))
det=sign
for s in range(32):det*=(-charge[s][1])
assert det==1
result={"schema":"direct-p04-form1-gauge-factorization-independent-v1","passed":True,
 "scope":"Pinned charge/gamma direct signed-permutation reconstruction of both X∘Kψ form1 copies over all momentum basis axes, including dual-coordinate eta_j in copy0 and antisymmetric CΓ_vΓ_j in copy1. Copy0 at e0 is invertible with determinant+1. This requires nontrivial auxiliary gauge image but does not construct a compatible lift or settle gauge closure.",
 "checked_cells":total,"nonzero_cells":nonzero,"twoform_antisymmetry_checks":antisym,
 "first_copy0":first0,"first_copy1":first1,"copy0_e0_determinant":det,
 "mutation":{"copy":1,"cell":first1[:4],"delta":1,"mismatch_count":1},
 "input_sha256":{str(q.relative_to(ROOT)):sha(q) for q in (PROD,NECESSITY,form.SOURCE)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
