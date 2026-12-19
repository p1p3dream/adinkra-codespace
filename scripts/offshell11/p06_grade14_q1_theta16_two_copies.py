#!/usr/bin/env python3
"""Export both archived theta16 00100 copies with exact cyclic CUDA typing."""
from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path

from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade20_q3_20100_cyclic_payload import metric, reverse32, weight
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE=ROOT/"docs/11d-offshell-work/P06"
ARCHIVE=ROOT/"data/eleven_dimensional_spinor_bridge"
TARGET=highest("00100")


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def source_to_cuda(source):
    opposite={}
    for mask,value in source.items():
        m=reverse32(mask)
        factor=1  # (-1)^(16*15/2)
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        opposite[m]=factor*value
    assert all(weight(m)==tuple(-x for x in TARGET) for m in opposite)
    assert all(not source_step(opposite,r,False) for r in range(4))
    payload={};phases=set()
    for m,value in opposite.items():
        input_mask=m^0xffffffff
        formal_mask=reverse32(input_mask)
        d=formal_mask.bit_count()
        assert d==16
        bridge=-1 if (sum(i for i in range(32) if formal_mask>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal_mask>>i&1:bridge*=sign(i)
        adapter=-1 if (d*(d-1)//2)&1 else 1
        for i in range(32):
            if input_mask>>i&1:adapter*=metric(i if i<16 else 31-i)
        phases.add(bridge*adapter)
        payload[input_mask]=value*bridge*adapter
    assert len(payload)==len(source) and len(phases)==1
    return payload,sorted(phases)


def main():
    basis=weight_basis(16,TARGET,half_groups(0),half_groups(16))
    assert len(basis)==431724
    entries=[];vectors=[];payloads=[]
    for copy in (1,2):
        archive=ARCHIVE/f"level16_00100_highest_weight_kernel_{copy}.i16le"
        raw=archive.read_bytes()
        assert len(raw)==2*len(basis)
        coeff=struct.unpack("<"+"h"*len(basis),raw)
        source={m:v for m,v in zip(basis,coeff) if v}
        assert source and all(not source_step(source,r,True) for r in range(5))
        payload,phases=source_to_cuda(source)
        vectors.append(source);payloads.append(payload)
        path=BASE/f"actual-image-curvature-fourform-grade14-q1-theta16-00100-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
        entries.append({"copy":copy,"archive":str(archive.relative_to(ROOT)),
                        "archive_sha256":sha(archive),"source_support":len(source),
                        "payload_support":len(payload),"cyclic_phase":phases,
                        "payload":str(path.relative_to(ROOT)),"payload_sha256":sha(path),
                        "first_theta":list(min(source.items())),"first_cuda":list(min(payload.items()))})
    geometric_path=BASE/"actual-image-curvature-fourform-grade14-q1-theta16-00100-longitudinal.bin"
    blob=geometric_path.read_bytes();assert blob[:8]==b"P06PSGH1"
    n=struct.unpack_from("<I",blob,8)[0]
    geometric=dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(n))
    assert set(geometric)==set(payloads[1])
    first=min(geometric)
    assert geometric=={m:(geometric[first]//payloads[1][first])*v for m,v in payloads[1].items()}
    factor=geometric[first]//payloads[1][first]
    witness=next((m,v,0) for m,v in sorted(payloads[0].items()) if m not in payloads[1])
    report={"schema":"p06-grade14-q1-theta16-two-copy-cyclic-v1","passed":True,
            "source_irrep":"00100","source_weight":list(TARGET),
            "source_weight_basis_columns":len(basis),"entries":entries,
            "geometric_equals_factor_times_copy2":factor,
            "geometric_payload_sha256":sha(geometric_path),
            "independence_witness_cuda":list(witness),
            "scope":"Both exact theta16 B5 highest copies exported as formal-degree16 GPU payloads. Copy1 supplies the missing independent q1 channel. Physical Hom scale remains free; C_sigma and selector untested."}
    out=BASE/"actual-image-curvature-fourform-grade14-q1-theta16-00100-copies.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(out),factor,[x["payload_support"] for x in entries])


if __name__=="__main__":main()
