#!/usr/bin/env python3
"""Independent common-parameter grade14 q5 h0 source and rotor projection."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
MANIFEST=BASE/"actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
GPU=BASE/"actual-image-curvature-fourform-grade14-q5-theta24-30010-longitudinal.bin"
H0=BASE/"actual-image-curvature-fourform-grade14-q5-theta24-30010-common-h0-split.bin"
GAMMA=ROOT/"results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT=BASE/"actual-image-curvature-fourform-grade14-q5-h0-independent-audit.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def reverse32(x):return int(f"{x:032b}"[::-1],2)


def sg(i):return -1 if (i&21).bit_count()&1 else 1


def parse(path,magic):
    raw=path.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from("<I",raw,8)
    assert len(raw)==12+12*n
    out=dict(struct.unpack_from("<Iq",raw,12+12*i) for i in range(n))
    assert len(out)==n
    return out


def bridge(formal):
    d=formal.bit_count()
    b=(-1 if (sum(i for i in range(32) if formal>>i&1)+d*(d+1)//2)&1 else 1)
    for i in range(32):
        if formal>>i&1:b*=sg(i)
    return b


def main():
    p=json.loads(MANIFEST.read_text())
    item=next(x for x in p["entries"] if x["name"]=="q5-theta24-30010")
    block=next(x for x in item["blocks"] if x["height"]==0)
    gpu=parse(GPU,b"P06PSGH1")
    original={}
    for m,v in gpu.items():
        assert m.bit_count()==8
        theta=reverse32(m^0xffffffff)
        fac=-1 if (24*23//2)&1 else 1
        for i in range(32):
            if theta>>i&1:fac*=sg(i)
        original[theta]=-v*fac
    for r in (2,1,0):original=source_step(original,r,False)
    assert original and all(m.bit_count()==24 for m in original)
    unit={(~m)&0xffffffff:bridge((~m)&0xffffffff)*v*(-1 if (24*23//2)&1 else 1)*
          np.prod([sg(i) for i in range(32) if m>>i&1])
          for m,v in original.items()}
    assert len(unit)==len(original)
    # Directly project the degree-eight inverse rotor to N=0. Every
    # occupied generator must select an upper-half output label.
    raw=GAMMA.read_bytes();assert raw[:8]==b"SQPGATE1"
    g=np.array(struct.unpack_from("<11264h",raw,72),dtype=np.int64).reshape(11,32,32)
    R=np.eye(32,dtype=np.int64)-g[0]@(g[1]+g[6])
    upper={i:[(j,int(R[j,i])) for j in range(16,32) if R[j,i]] for i in range(32)}
    projected=defaultdict(int)
    for m,v in unit.items():
        choices=[upper[i] for i in range(32) if m>>i&1]
        if any(not x for x in choices):continue
        # In this archived rotor each input has exactly one upper choice.
        assert all(len(x)==1 for x in choices)
        labels=[x[0][0] for x in choices]
        if len(set(labels))<len(labels):continue
        parity=sum(labels[a]>labels[b] for a in range(8) for b in range(a+1,8))
        out=sum(1<<i for i in labels)
        projected[out]+=int(v)*int(np.prod([x[0][1] for x in choices]))*(-1 if parity&1 else 1)
    assert all(v%2==0 for v in projected.values())
    projected={k:v//2 for k,v in projected.items() if v}
    stored=parse(H0,b"P06H14J1")
    assert projected==stored
    assert len(stored)==block["terms"]==70
    assert min(stored.items())==tuple(block["first_cell"])
    assert block["payload_sha256"]==sha(H0)
    assert item["source_sha256"]==sha(GPU)
    report={"schema":"p06-grade14-q5-h0-independent-audit-v1","passed":True,
            "bindings":{str(x.relative_to(ROOT)):sha(x) for x in (MANIFEST,GPU,H0,GAMMA)},
            "lowered_positive_source_terms":len(original),
            "formal_degree":8,"rotor_N0_terms":len(stored),"first_cell":list(min(stored.items())),
            "common_parameter":"A'=w1 wedge B, i_p A'=B/2; /2 is applied after rotor.",
            "scope":"Independent inverse cyclic, D5 lowering, direct N0 rotor projection and common-parameter factor for the q5 theta24 30010 h0 source. No Fhat selector row or source C_sigma membership is inferred."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),"h0_terms":len(stored)}))


if __name__=="__main__":main()
