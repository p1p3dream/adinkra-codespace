#!/usr/bin/env python3
"""Independent all-auxiliary constant-X source generation audit."""
from __future__ import annotations
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json

from certify_charge_channel_basis import permutation, product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"all_aux_source_generation_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=D/"all_aux_source_generation_v1.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
inventory_path=ROOT/"results/direct_splitting_p04_auxiliary_x0_inventory_20261031.json"
inventory=json.loads(inventory_path.read_text())
solution_path=ROOT/"results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
solution=json.loads(solution_path.read_text());assert sha(solution_path)==producer["source_sha256"]
xgate_path=ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/independent_v1.json"
xgate=json.loads(xgate_path.read_text());assert xgate["passed"]
join_path=D/"common_join_independent_v1.json"
joint=json.loads(join_path.read_text());assert joint["passed"] and joint["XY_rank"]==13
gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
raw=gamma_path.read_bytes();offset=8+2*1024*8
gamma=[permutation(raw[offset+1024*i:offset+1024*(i+1)]) for i in range(11)]
charge=permutation(raw[offset+11*1024:offset+12*1024])
eta=[-1]+[1]*10
ident=[(i,1) for i in range(32)]
def word(axes):
 z=ident
 for axis in axes:z=product(z,gamma[axis])
 return z
def pair(axes,s):return product(charge,word(axes))[s]
def hook_cell(k,i,J,v,s):
 scale=(k+1)*(12-k)
 out=defaultdict(int)
 def b(seq):
  if len(set(seq))!=len(seq):return None,0
  inv=sum(seq[a]>seq[b] for a in range(len(seq)) for b in range(a+1,len(seq)))
  t,z=pair(tuple(sorted(seq)),s)
  return t,(-1 if inv&1 else 1)*z
 def t(axis,axes):
  if axis!=v:return None,0
  spin,z=b(axes)
  return spin,eta[v]*z
 spin,z=t(i,J)
 if spin is not None:out[spin]+=(scale-(12-k))*z
 for r,j in enumerate(J):
  Jr=(i,)+tuple(J[:r])+tuple(J[r+1:])
  spin,z=t(j,Jr)
  if spin is not None:out[spin]-=(12-k)*(-1 if (r+1)&1 else 1)*z
  if i==j:
   tr=(v,)+tuple(J[:r])+tuple(J[r+1:])
   spin,z=b(tr)
   if spin is not None:out[spin]-=(k+1)*(-1 if r&1 else 1)*eta[i]*z
 return {t:z for t,z in out.items() if z}

# One-copy direct source cells, with gamma/Hodge signs independent of the
# producer's hook helper.
beta0,z0=pair((0,),0)
assert (beta0,z0)==(0,1)
form0=(0,0,z0)
hook1_cell=-20  # Sym2_0 formula at (v,a,b,s)=(0,0,0,0): -22+2.
assert 2*11*eta[0]*z0-2*eta[0]*z0==hook1_cell
h2=hook_cell(2,0,(0,1),0,0)
h3=hook_cell(3,0,(0,1,2),0,0)
assert h2.get(17)==-27 and h3.get(31)==-32
assert producer["one_copy_nonzero_source_cells"]=={"form0":[0,0,1],"hook1":[0,0,-20],"hook2":[0,17,-27],"hook3":[0,31,-32]}

active={name:tuple(values) for name,values in producer["active_irrep_dimensions"].items()}
expected={"form0":(1,1),"form1":(11,2),"form2":(55,2),"form3":(165,2),"hook1":(65,1),"hook2":(429,1),"hook3":(1430,1)}
assert active==expected and sum(d*c for d,c in active.values())==2387
labels={item["name"]:(item["dimension"],tuple(item["dynkin_label"])) for item in inventory["irreducibles"]}
labels["form0"]=labels["scalar"]
assert inventory["distinct_irreducibles"]==11
assert len({labels[name][1] for name in active})==7
assert all(labels[name][0]==d for name,(d,c) in active.items())
assert inventory["assumption"].startswith("The old bosonic carrier is V tensor S")
assert sum(item["source_dimension"] for item in inventory["degree_by_degree"])==11*32*32
assert [2*11,2*55,2*165]==producer["form_full_target_ranks"]

cov={}
for name,expected_sha in producer["covariance_receipt_sha256"].items():
 candidates=list(ROOT.glob(f"results/direct_splitting_p04_aux*_20261031/variance_canary.json"))
 matches=[p for p in candidates if sha(p)==expected_sha]
 assert len(matches)==1 and json.loads(matches[0].read_text())["passed"]
 cov[name]=str(matches[0].relative_to(ROOT))

receipt={"schema":"direct-p04-all-aux-source-generation-independent-v1","passed":True,
 "scope":"Pinned-gamma direct one-copy scalar/symmetric-tracefree/hook source-cell checks, B5 distinct-label and 11,264-source-dimension inventory, audited full constant-X ranks on all two-copy form targets, seven Lorentz covariance receipts, and exact common 14-variable first-jet join. By semisimplicity and isotypic separation X surjects onto the frozen 2,387D auxiliary. A polynomial idempotent commuting with these frozen arrows has scalar constant term and hence is zero or identity by constant rank over the connected momentum space. This excludes no changed arrows, gauge quotient, old bosons, additional fermions or full closure.",
 "active_irrep_dimensions":active,"full_auxiliary_dimension":2387,
 "source_dimension":11264,"direct_hook2_cell":h2.get(17),"direct_hook3_cell":h3.get(31),
 "covariance_receipt_paths":cov,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (producer_path,inventory_path,solution_path,xgate_path,join_path,gamma_path)}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
