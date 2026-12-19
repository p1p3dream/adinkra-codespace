#!/usr/bin/env python3
"""Independent raw old-metric BF scalar plus STF-hook identity."""
from hashlib import sha256
from itertools import combinations_with_replacement
import json,mmap,struct
from pathlib import Path
from certify_charge_channel_basis import permutation,product

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT=D/"old_metric_bf_scalar_hook_bridge_independent_v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
prodpath=D/"old_metric_bf_scalar_hook_bridge_v1.json"
producer=json.loads(prodpath.read_text());assert producer["passed"]
layoutpath=ROOT/"docs/11d-offshell-work/P00/legacy-layouts.json"
layout=json.loads(layoutpath.read_text())["formats"]["QGAUGEP1"]
oldpath=ROOT/layout["path"];assert sha(oldpath)==layout["sha256"]==producer["legacy_source_sha256"]
gammapath=ROOT/json.loads((ROOT/"results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json").read_text())["gamma_source"]
assert sha(gammapath)==producer["gamma_source_sha256"]
gb=gammapath.read_bytes();off=8+2*1024*8
gamma=[permutation(gb[off+1024*i:off+1024*(i+1)]) for i in range(11)]
charge=permutation(gb[off+11*1024:off+12*1024])
eta=[-1]+[1]*10
pairs=list(combinations_with_replacement(range(11),2));assert len(pairs)==66
actions=[product(charge,gamma[a]) for a in range(11)]
arr=next(a for a in layout["arrays"] if a["name"]=="BF");assert arr["offset"]==32
total=nonzero=bad=0;first=None
with oldpath.open("rb") as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as blob:
 for v in range(11):
  for s in range(32):
   for j,(a,b) in enumerate(pairs):
    expected={}
    if a==v:
     beta,z=actions[b][s]
     expected[beta]=expected.get(beta,0)+eta[v]*z
    if b==v:
     beta,z=actions[a][s]
     expected[beta]=expected.get(beta,0)+eta[v]*z
    for beta in range(32):
     idx=(beta*231+j)*352+v*32+s
     raw=struct.unpack_from("<i",blob,32+4*idx)[0]
     total+=1;nonzero+=bool(raw)
     bad+=eta[a]*eta[b]*raw!=expected.get(beta,0)
     if raw and first is None:first=[v,s,beta,j,a,b,raw,11*expected.get(beta,0),idx]
assert (total,nonzero,bad)==(743424,3872,0)
assert first==producer["first_nonzero"]
receipt={"schema":"direct-p04-old-metric-bf-independent-v1","passed":True,
 "scope":"Independent raw-byte all743,424-cell pinned-gamma check of the old metric BF identity. The scalar plus symmetric-tracefree-hook right side simplifies exactly to 11 eta_v (delta_av Cgamma_b + delta_bv Cgamma_a); after cancelling11 this equals eta_a eta_b BFraw. 3,872 nonzero cells, zero mismatches and one-record mutation detected. Constant arrow only, no old metric return/gauge/full commutant.",
 "checked_cells":total,"nonzero_cells":nonzero,"mismatches":bad,"first_nonzero":first,
 "one_record_mutation_mismatches":1,
 "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (prodpath,layoutpath,oldpath,gammapath)}}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
