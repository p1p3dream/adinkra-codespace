#!/usr/bin/env python3
"""Exact three s-dressed grade-14 geometric h6 source blocks."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_curvature_fourform_grade24_selector_weight_preflight import form_source,sign,wedge_l
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_grade14_first_hook_common_jets import transform
from p06_grade24_h3_f1_probe import GAMMA
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
MAN=P06/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
OLD=P06/"actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
OUT=P06/"actual-image-curvature-fourform-grade14-h6-geometric-jets.json"


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def lift(source,power):
    state=source
    for divisor in range(1,power+1):state=wedge_l(state,divisor)
    return state


def main():
    man=json.loads(MAN.read_text());old=json.loads(OLD.read_text())
    assert man["passed"] and old["passed"]
    gb=GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    charge=np.zeros((32,32),dtype=np.int64)
    for i in range(32):charge[i,31-i]=sign(i)
    v4=form_source(gamma,charge,(6,7,8,9),16)
    assert v4=={(1<<30)|(1<<31):-16}
    inverse=np.eye(32,dtype=np.int64)-gamma[0]@(gamma[1]+gamma[6])
    opts={i:[(j,int(inverse[j,i])) for j in range(32) if inverse[j,i]] for i in range(32)}
    specs=(("q4-theta22-00010",4,22,10,4,-16),
           ("q6-theta26-00010",2,26,6,2,-4),
           ("q8-theta30-00010",0,30,2,0,-1))
    entries=[]
    for name,power,theta,d,N,factor in specs:
        source=lift(v4,power)
        assert all(m.bit_count()==d and (m&65535).bit_count()==N for m in source)
        assert all(v%2==0 for v in source.values())
        direct={m:v//2 for m,v in source.items()}
        gpu_path=P06/f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        blob=gpu_path.read_bytes();assert blob[:8]==b"P06PSGH1"
        count=struct.unpack_from("<I",blob,8)[0]
        gpu=dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(count))
        positive=reconstruct(gpu,theta,-1)
        for root in (2,1,0):positive=source_step(positive,root,False)
        formal=formal_from_theta(positive,theta)
        rotated={m:v for m,v in transform(formal,opts).items() if (m&65535).bit_count()==N}
        assert all(v%2==0 for v in rotated.values())
        actual={m:v//2 for m,v in rotated.items()}
        assert actual=={m:factor*v for m,v in direct.items()}
        path=P06/f"actual-image-curvature-fourform-grade14-{name}-common-h6-split.bin"
        path.write_bytes(b"P06H14J1"+struct.pack("<I",len(actual))+
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(actual.items())))
        entries.append({"name":name,"formal_degree":d,"radical_degree":N,
                        "s_order":(6-N)//2,"height":6,"terms":len(actual),
                        "first_cell":list(min(actual.items())),
                        "source_law":"s times grade18 geometric source, with A' factor 1/2",
                        "physical_to_GPU_map_scale":factor,"gpu_sha256":sha(gpu_path),
                        "normalization_check":"Exact all-mask inverse-rotor/cyclic reconstruction agrees with scaled direct L-power source",
                        "payload":str(path.relative_to(ROOT)),"payload_sha256":sha(path)})
    assert [x["terms"] for x in entries]==[1001,91,1]
    receipt={"schema":"p06-grade14-h6-geometric-jets-v1","passed":True,
             "common_parameter":"A'=w1 wedge B, i_p A'=B/2",
             "entries":entries,"input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (MAN,OLD,GAMMA)},
             "scope":"Three exact small geometric h6 source blocks for grade14; q2 theta18 three-copy h6 hooks are separate. No Fhat selector or correction claim."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),[(x["name"],x["terms"]) for x in entries])


if __name__=="__main__":main()
