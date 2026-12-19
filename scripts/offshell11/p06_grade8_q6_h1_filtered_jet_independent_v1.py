#!/usr/bin/env python3
"""Independent grade8 q6 first N1 split-jet pair-rotor replay."""
from hashlib import sha256
import json
import math
from pathlib import Path
import struct

import numpy as np
from p06_grade16_aux_hook_independent_audit import parse,reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PROD=P06/"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-v1.json"
MAN=P06/"actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
SOURCE_AUDIT=P06/"actual-image-curvature-fourform-grade8-q6-longitudinal-independent-v1.json"
GAMMA=ROOT/"results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT=P06/"actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-independent-v1.json"
assert not OUT.exists()
def sha(p):return sha256(p.read_bytes()).hexdigest()
p=json.loads(PROD.read_text());m=json.loads(MAN.read_text());a=json.loads(SOURCE_AUDIT.read_text())
assert p["passed"] and m["passed"] and a["passed"]
entry=m["entries"][28]
assert (entry["q"],entry["theta"],entry["irrep"],entry["copy"],entry["s_power"],entry["formal_degree"])==(6,20,"40010",1,0,12)
path=ROOT/entry["payload"];assert sha(path)==entry["payload_sha256"]
cyclic=parse(path,b"P06PSGH1")
theta=reconstruct(cyclic,20,-1)
for root in (2,1,0):theta=source_step(theta,root,False)
formal=formal_from_theta(theta,20)
assert len(formal)==171980 and all(mask.bit_count()==12 for mask in formal)
blob=GAMMA.read_bytes();assert blob[:8]==b"SQPGATE1"
g=np.frombuffer(blob,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
c=g[0]@(g[1]+g[6]);h=np.eye(32,dtype=np.int64)+c;hinv=np.eye(32,dtype=np.int64)-c
assert np.array_equal(h@hinv,2*np.eye(32,dtype=np.int64))
signs=[int(h[16+i,i]) for i in range(16)]
assert all(abs(z)==1 for z in signs)
meta,numer=selected_radical(formal,1,[-z for z in signs],materialize=True)
assert numer and all(v%2==0 for v in numer.values())
split={mask:value//2 for mask,value in numer.items() if value}
assert len(split)==204 and all((mask&65535).bit_count()==1 and mask.bit_count()==12 for mask in split)
payload=ROOT/p["split_payload"];raw=payload.read_bytes();assert raw[:8]==b"P06H8J01"
n,=struct.unpack_from("<I",raw,8);assert len(raw)==12+12*n and n==204
arch=dict(struct.iter_unpack("<Iq",memoryview(raw)[12:]))
assert arch==split and sha(payload)==p["split_sha256"]
first=list(min(split.items()));gcd=math.gcd(*split.values())
assert first==p["split_first_cell"]==[3488710656,22440]
assert gcd==p["split_gcd"]==22440
result={"schema":"p06-grade8-q6-theta20-40010-h1-filtered-jet-independent-v1","passed":True,
 "scope":"Independent cyclic source reconstruction and pair-factorized inverse H exterior rotor with N1 filter and common /2. All204 split payload records agree byte-level source normalization, first cell and gcd. First actual source jet only; full Fhat target, h0 correction quotient, C-sigma and selector remain open.",
 "source_index":28,"formal_support":len(formal),"split_support":len(split),
 "split_first_cell":first,"split_gcd":gcd,"pair_group_count":meta["groups"],
 "input_sha256":{str(q.relative_to(ROOT)):sha(q) for q in (PROD,MAN,SOURCE_AUDIT,path,GAMMA,payload)}}
OUT.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT))
