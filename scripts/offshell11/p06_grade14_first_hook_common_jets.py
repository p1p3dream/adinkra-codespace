#!/usr/bin/env python3
"""Exact common-parameter split jets for grade14 q4/q5 first hook channels."""
from __future__ import annotations

import hashlib
import json
import math
import struct
from collections import Counter,defaultdict
from pathlib import Path

import numpy as np

from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade24_h3_f1_probe import GAMMA

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
OUT=BASE/"actual-image-curvature-fourform-grade14-first-hook-common-jets.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def expand(mask:int,value:int,opts:dict[int,list[tuple[int,int]]])->dict[int,int]:
    out={0:value}
    for old in range(32):
        if not mask>>old&1:continue
        nxt={}
        for word,coefficient in out.items():
            for new,c in opts[old]:
                if word>>new&1:continue
                s=-1 if (word>>(new+1)).bit_count()%2 else 1
                m=word|(1<<new)
                nxt[m]=nxt.get(m,0)+coefficient*c*s
        out={m:v for m,v in nxt.items() if v}
    return out


def transform(source,opts):
    out=defaultdict(int)
    for m,v in source.items():
        for mm,vv in expand(m,v,opts).items():out[mm]+=vv
    return {m:v for m,v in out.items() if v}


def parse(path):
    b=path.read_bytes();assert b[:8]==b"P06PSGH1"
    n=struct.unpack_from("<I",b,8)[0]
    assert len(b)==12+12*n
    return dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))


def main():
    gb=GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    g=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    ident=np.eye(32,dtype=np.int64)
    forward=ident+g[0]@(g[1]+g[6]);inverse=ident-g[0]@(g[1]+g[6])
    assert np.array_equal(forward@inverse,2*ident)
    opts={i:[(j,int(inverse[j,i])) for j in range(32) if inverse[j,i]] for i in range(32)}
    assert all(len(v)==2 for v in opts.values())
    specs=[("q5-theta24-30010",24,5,-1),
           *[(f"q4-theta22-20010-copy{c}",22,4,-1) for c in (1,2,3)],
           ("q4-theta22-30100",22,4,-1)]
    entries=[]
    for name,theta,q,phase in specs:
        path=BASE/f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        positive=reconstruct(parse(path),theta,phase)
        for root in (2,1,0):positive=source_step(positive,root,False)
        unit=formal_from_theta(positive,theta)
        split=transform(unit,opts)
        d=32-theta
        by_n=Counter((m&65535).bit_count() for m in split)
        blocks=[]
        for N,count in sorted(by_n.items()):
            exponent=q-1+N-d//2
            assert exponent>=0 and exponent%2==0
            order=exponent//2;h=N+2*order
            subset={m:v for m,v in split.items() if (m&65535).bit_count()==N}
            assert all(v%2==0 for v in subset.values())
            actual={m:v//2 for m,v in subset.items()}
            payload=BASE/f"actual-image-curvature-fourform-grade14-{name}-common-h{h}-split.bin"
            payload.write_bytes(b"P06H14J1"+struct.pack("<I",len(actual))+
                                b"".join(struct.pack("<Iq",m,v) for m,v in sorted(actual.items())))
            blocks.append({"N":N,"s_order":order,"height":h,"terms":len(actual),
                           "gcd":math.gcd(*actual.values()),"first_cell":list(min(actual.items())),
                           "payload":str(payload.relative_to(ROOT)),"payload_sha256":sha(payload)})
        entries.append({"name":name,"theta_degree":theta,"formal_degree":d,
                        "momentum_degree":q,"unit_source_terms":len(unit),
                        "split_source_terms":len(split),
                        "rotor_integer_scale":1<<(d//2),
                        "common_parameter_factor":"1/2 from i_p(w1 wedge B)=B/2",
                        "source_sha256":sha(path),"blocks":blocks,
                        "lowest_height":min(x["height"] for x in blocks)})
    assert [x["lowest_height"] for x in entries]==[0,2,2,2,2]
    receipt={"schema":"p06-grade14-first-hook-common-jets-v1","passed":True,
             "parameter":"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
             "entries":entries,"gamma_sha256":sha(GAMMA),
             "scope":"Exact q5 30010 and four q4 20010/30100 split-source jets with common physical input. q5 starts h0, q4 starts h2. No Fhat selector or complete lower-channel height inventory."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),[(x["name"],[(b["height"],b["terms"]) for b in x["blocks"]]) for x in entries])


if __name__=="__main__":main()
