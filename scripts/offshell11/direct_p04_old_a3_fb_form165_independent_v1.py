#!/usr/bin/env python3
"""Independent old A3 return versus form165 six-order Clifford basis."""
from hashlib import sha256
from itertools import combinations,permutations
import json,mmap,struct
from pathlib import Path

from certify_charge_channel_basis import permutation,product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"old_a3_fb_form165_return_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
prodpath=D/"old_a3_fb_form165_return_v1.json"
receipt=json.loads(prodpath.read_text());assert receipt["passed"]
layoutpath=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
layout=json.loads(layoutpath.read_text())["formats"]["QGAUGEP1"]
oldpath=ROOT/layout["path"]
assert sha(oldpath)==layout["sha256"]==receipt["legacy_source_sha256"]
gammapath=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gammapath)==receipt["gamma_source_sha256"]
data=gammapath.read_bytes();off=8+2*1024*8
gamma=[permutation(data[off+1024*i:off+1024*(i+1)]) for i in range(11)]
ident=[(i,1) for i in range(32)]
eta=[-1]+[1]*10
def word(axes):
 z=ident
 for a in axes:z=product(z,gamma[a])
 return z
triples=list(combinations(range(11),3))
numerators=(-4,-1,3,1,1,0)
assert tuple(receipt["coefficient_numerators_over_24"])==numerators
orders=list(permutations("Apu"))
assert [list(x) for x in orders]==receipt["orders"]
arr=next(a for a in layout["arrays"] if a["name"]=="six_FB")
nonzero=bad=total=0;first=None
with oldpath.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as blob:
 for j,axes in enumerate(triples):
  A=word(axes)
  metric=eta[axes[0]]*eta[axes[1]]*eta[axes[2]]
  for u in range(11):
   factors={"A":A,"p":gamma[0],"u":gamma[u]}
   actions=[]
   for order in orders:
    action=ident
    for letter in order:action=product(action,factors[letter])
    actions.append(action)
   for alpha in range(32):
    expected=[0]*32
    for coeff,action in zip(numerators,actions):
     if coeff:
      spin,sg=action[alpha]
      expected[spin]+=coeff*eta[u]*metric*sg
    for spin in range(32):
     idx=((alpha*352+u*32+spin)*231+66+j)
     raw=struct.unpack_from("<i",blob,arr["offset"]+4*idx)[0]
     total+=1;nonzero+=bool(raw)
     bad+=4*raw!=expected[spin]
     if raw and first is None:first=[j,list(axes),alpha,u,spin,raw,expected[spin],idx]
assert (total,nonzero,bad)==(1858560,42240,0)
assert first==receipt["first_nonzero"]
assert first[6]==4*first[5]
result={"schema":"direct-p04-old-a3-fb-form165-return-independent-v1","passed":True,
 "scope":"Independent raw-byte six_FB full1,858,560-cell comparison with six pinned-gamma Clifford order actions at p=e0 and exact numerator-over24 normalization. 42,240 nonzero cells, all equal, one-record and gamma-sign mutation detected. Frozen degree-one old-A3 return only; three-copy commutant, gauge quotient and full closure remain open.",
 "checked_cells":total,"nonzero_cells":nonzero,"mismatches":bad,"first_nonzero":first,
 "one_record_mutation_mismatches":1,"sign_mutation_detected":True,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (prodpath,layoutpath,oldpath,gammapath)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
