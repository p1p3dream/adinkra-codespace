#!/usr/bin/env python3
"""Exact common-parameter split jets for grade-16 q4/q5 hook sources."""

from __future__ import annotations

import hashlib
import json
import math
import struct
from pathlib import Path

import numpy as np

from p06_curvature_fourform_grade24_selector_weight_preflight import sign
from p06_grade20_q3_20100_cyclic_payload import reverse32
from p06_grade20_q3_h3_selector_span import exterior_transform
from p06_psi_gamma_traceless_highest import source_step


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
GAMMA=ROOT/"results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SOURCE=P06/"actual-image-curvature-fourform-grade16-aux-hook-sources.json"


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def parse(path:Path)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==b"P06G16L1"
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    d=dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))
    assert len(d)==n
    return d


def formal_from_theta(source:dict[int,int],theta_degree:int)->dict[int,int]:
    d=32-theta_degree;out={}
    for mask,value in source.items():
        theta=reverse32(mask)
        factor=-1 if (theta_degree*(theta_degree-1)//2)&1 else 1
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        formal=reverse32(theta^0xffffffff)
        assert formal.bit_count()==d
        bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal>>i&1:bridge*=sign(i)
        out[formal]=factor*bridge*value
    assert len(out)==len(source)
    return out


def save(label:str,copy:int,height:int,state:dict[int,int])->tuple[str,str]:
    p=P06/f"actual-image-curvature-fourform-grade16-aux-{label}-copy{copy}-common-h{height}-split.bin"
    p.write_bytes(b"P06H16J1"+struct.pack("<I",len(state))+b"".join(
        struct.pack("<Iq",mask,value) for mask,value in sorted(state.items())))
    return str(p.relative_to(ROOT)),sha(p)


def main()->None:
    s=json.loads(SOURCE.read_text());assert s["passed"]
    b=GAMMA.read_bytes();assert b[:8]==b"SQPGATE1"
    gamma=np.frombuffer(b,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    ident=np.eye(32,dtype=np.int64)
    rotor=gamma[0]@(gamma[1]+gamma[6])
    forward,inverse=ident+rotor,ident-rotor
    assert np.array_equal(forward@inverse,2*ident)
    entries=[]
    for label,key,theta,q_power in (("20010","q4_20010",24,3),("20100","q5_20100",26,4)):
        for item in s[key]:
            if item.get("seed_zero"):continue
            copy=item["copy"]
            state=parse(ROOT/item["descendant_payload"])
            for r in (2,1,0):state=source_step(state,r,False)
            assert state
            d=32-theta
            unit=formal_from_theta(state,theta)
            rotor_scale=1<<(d//2)
            split=exterior_transform(unit,inverse,rotor_scale)
            back=exterior_transform(split,forward,rotor_scale)
            assert back=={m:(1<<d)*v for m,v in unit.items()}
            blocks=[]
            for N in sorted(set((m&65535).bit_count() for m in split)):
                raw={m:v for m,v in split.items() if (m&65535).bit_count()==N}
                # For the common regular parameter A'=w1 wedge B,
                # i_p A'=B/2. The archived z-frame line has i_p A=B.
                assert all(v%2==0 for v in raw.values())
                physical={m:v//2 for m,v in raw.items()}
                exponent=q_power+N-d//2
                assert exponent>=0 and exponent%2==0
                order=exponent//2
                height=N+2*order
                path,digest=save(label,copy,height,physical)
                blocks.append({"N":N,"s_order":order,"height":height,
                               "source_terms":len(physical),"source_gcd":math.gcd(*physical.values()),
                               "first_cell":list(min(physical.items())),
                               "split_payload":path,"split_payload_sha256":digest})
            entries.append({"label":label,"copy":copy,"theta_degree":theta,"formal_degree":d,
                            "U_momentum_degree":q_power,"positive_D5_source_sha256":item["descendant_sha256"],
                            "unit_terms":len(unit),"split_terms":len(split),"rotor_scale":rotor_scale,
                            "rotor_roundtrip":True,"common_parameter_scale":"1/2 from i_p(w1 wedge B)=B/2",
                            "blocks":blocks})
    assert len(entries)==3
    receipt={"schema":"p06-grade16-aux-hook-common-jets-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), p(s)=v1+s w1, i_p A'=B/2",
             "entries":entries,"gamma_sha256":sha(GAMMA),
             "input_sha256":{str(SOURCE.relative_to(ROOT)):sha(SOURCE)},
             "scope":"Exact split-frame source jets for two q4 20010 and one q5 20100 hook target lines on one common regular parameter. Free target Hom scales fixed by stored D5 payload convention. No Fhat/selector or constrained correction test."}
    out=P06/"actual-image-curvature-fourform-grade16-aux-hook-common-jets.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),[(e["label"],e["copy"],[(b["N"],b["height"],b["source_terms"]) for b in e["blocks"]]) for e in entries])


if __name__=="__main__":main()
