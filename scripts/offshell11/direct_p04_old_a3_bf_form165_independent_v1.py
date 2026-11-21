#!/usr/bin/env python3
"""Independent full old A3 BF to repeated form165 X0 signed bridge."""
from __future__ import annotations
from hashlib import sha256
from itertools import combinations
import json
import mmap
from pathlib import Path
import struct

from certify_charge_channel_basis import permutation,product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"old_a3_bf_form165_bridge_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
producer_path=D/"old_a3_bf_form165_bridge_v1.json"
producer=json.loads(producer_path.read_text());assert producer["passed"]
layout_path=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
layout=json.loads(layout_path.read_text())["formats"]["QGAUGEP1"]
source_path=ROOT/layout["path"]
assert sha(source_path)==producer["legacy_source_sha256"]==layout["sha256"]
gamma_path=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gamma_path)==producer["gamma_source_sha256"]
gb=gamma_path.read_bytes();off=8+2*1024*8
gamma=[permutation(gb[off+1024*i:off+1024*(i+1)]) for i in range(11)]
charge=permutation(gb[off+11*1024:off+12*1024])
ident=[(i,1) for i in range(32)]
eta=[-1]+[1]*10
def word(axes):
 z=ident
 for a in axes:z=product(z,gamma[a])
 return z
triples=list(combinations(range(11),3))
assert len(triples)==165
acts={tuple(a for a in tri if a!=v):product(charge,word(tuple(a for a in tri if a!=v)))
      for v in range(11) for tri in triples if v in tri}
nonzero=plain=bad=total=0;first=None;firstplain=None
with source_path.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as blob:
 for v in range(11):
  for s in range(32):
   for j,tri in enumerate(triples):
    metric=eta[tri[0]]*eta[tri[1]]*eta[tri[2]]
    if v in tri:
     rem=tuple(a for a in tri if a!=v)
     beta,sg=acts[rem][s]
     x0=eta[v]*(-1 if tri.index(v)&1 else 1)*sg
    else:
     beta=-1;x0=0
    for b in range(32):
     idx=(b*231+66+j)*352+v*32+s
     actual=struct.unpack_from("<i",blob,32+4*idx)[0]
     value=x0 if b==beta else 0
     target=-metric*value
     total+=1;nonzero+=bool(actual)
     plain+=actual!=value
     bad+=actual!=target
     if actual and first is None:first=[v,s,b,j,list(tri),actual,value,metric,idx]
     if actual!=value and firstplain is None:firstplain=[v,s,b,j,list(tri),actual,value]
assert (total,nonzero,plain,bad)==(1858560,15840,11520,0)
with source_path.open("rb") as f:
 for record in (producer["first_nonzero"],producer["first_plain_mismatch"]):
  v,s,b,j,axes,actual,value=record[:7]
  assert axes==list(triples[j])
  idx=(b*231+66+j)*352+v*32+s
  f.seek(32+4*idx)
  assert struct.unpack("<i",f.read(4))[0]==actual
  if v in axes:
   rem=tuple(a for a in axes if a!=v)
   beta,sg=acts[rem][s]
   expected=eta[v]*(-1 if axes.index(v)&1 else 1)*sg if b==beta else 0
  else:expected=0
  assert expected==value
assert first[5]==-first[7]*first[6]
receipt={"schema":"direct-p04-old-a3-bf-form165-bridge-independent-v1","passed":True,
 "scope":"Independent raw-byte QGAUGEP1 BF scan of all1,858,560 old-threeform/form165 X0 cells, using pinned gamma/charge and direct exterior contraction. Exact signed identity BF=-eta(triple)X0, 15,840 nonzero cells, 11,520 mismatches to unsigned BF=X0, one-record and metric-sign mutation detected. Degree-zero interface only, no three-copy projector, return arrow, gauge descent or closure.",
 "checked_cells":total,"nonzero_cells":nonzero,"unsigned_mismatches":plain,"signed_mismatches":bad,
 "first_nonzero":first,"first_unsigned_mismatch":firstplain,
 "one_record_mutation_signed_mismatches":1,"metric_sign_mutation_first_cell_mismatch":True,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (producer_path,layout_path,source_path,gamma_path)}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
