#!/usr/bin/env python3
"""Exact D5 longitudinal120 descendants of the two theta18 00010 copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from pathlib import Path

from p06_grade14_q1_theta16_two_copies import source_to_cuda
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"))
from generate_level18_direct_kernels import half_groups,highest,weight_basis

BASE=ROOT/"docs/11d-offshell-work/P06"
ARCHIVE=ROOT/"data/eleven_dimensional_spinor_bridge"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def cyclic(source):
    # The theta16 q1 exporter uses the same invariant C/top map, but its
    # source_to_cuda has a fixed degree. Repeat it with theta18's parity.
    from p06_curvature_fourform_theta28_scalar_gate import sign
    from p06_grade20_q3_20100_cyclic_payload import metric, reverse32, weight
    opposite={}
    for m,v in source.items():
        factor=-1 # (-1)^(18*17/2)
        for i in range(32):
            if m>>i&1:factor*=sign(i)
        opposite[reverse32(m)]=factor*v
    assert all(weight(m)==(-2,-2,-2,0,0) for m in opposite)
    assert all(not source_step(opposite,r,False) for r in range(4))
    payload={};phases=set()
    for m,v in opposite.items():
        input_mask=m^0xffffffff
        formal_mask=reverse32(input_mask)
        d=formal_mask.bit_count();assert d==14
        bridge=-1 if (sum(i for i in range(32) if formal_mask>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal_mask>>i&1:bridge*=sign(i)
        adapter=-1 if (d*(d-1)//2)&1 else 1
        for i in range(32):
            if input_mask>>i&1:adapter*=metric(i if i<16 else 31-i)
        phases.add(bridge*adapter)
        payload[input_mask]=v*bridge*adapter
    assert len(payload)==len(source) and len(phases)==1
    return payload,sorted(phases)


def main():
    basis=weight_basis(18,highest("00010"),half_groups(0),half_groups(16))
    assert len(basis)==280014
    entries=[];payloads=[]
    for copy in (1,2):
        archive=ARCHIVE/f"level18_00010_highest_weight_kernel_{copy}.i16le"
        raw=archive.read_bytes();assert len(raw)==2*len(basis)
        values=struct.unpack("<"+"h"*len(basis),raw)
        seed={m:v for m,v in zip(basis,values) if v}
        assert all(not source_step(seed,r,True) for r in range(5))
        # Root e4=alpha4+alpha5 lowers the B5 four-form highest to the
        # D5 longitudinal three-form highest. F5 F4 is zero here.
        state=source_step(source_step(seed,3,False),4,False)
        assert state and all(not source_step(state,r,True) for r in range(4))
        assert not fifth(state)
        assert all(tuple(sum(WEIGHTS[i][a] for i in range(32) if m>>i&1)
                         for a in range(5))==(2,2,2,0,0) for m in state)
        divisor=math.gcd(*state.values())
        state={m:v//divisor for m,v in state.items()}
        payload,phases=cyclic(state)
        payloads.append(payload)
        path=BASE/f"actual-image-curvature-fourform-grade14-q2-theta18-00010-copy{copy}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1"+struct.pack("<I",len(payload))+
                         b"".join(struct.pack("<Iq",m,v) for m,v in sorted(payload.items())))
        entries.append({"copy":copy,"archive":str(archive.relative_to(ROOT)),
                        "archive_sha256":sha(archive),"seed_support":len(seed),
                        "D5_support":len(state),"source_divisor":divisor,
                        "cyclic_phase":phases,"payload":str(path.relative_to(ROOT)),
                        "payload_sha256":sha(path),"payload_first":list(min(payload.items()))})
    geometric_path=BASE/"actual-image-curvature-fourform-grade14-q2-theta18-00010-longitudinal.bin"
    blob=geometric_path.read_bytes();assert blob[:8]==b"P06PSGH1"
    n=struct.unpack_from("<I",blob,8)[0]
    geometric=dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(n))
    assert set(geometric)==set(payloads[1])
    first=min(geometric)
    factor=geometric[first]//payloads[1][first]
    assert geometric=={m:factor*v for m,v in payloads[1].items()}
    witness=next((m,v,0) for m,v in sorted(payloads[0].items()) if m not in payloads[1])
    report={"schema":"p06-grade14-q2-theta18-00010-two-copy-v1","passed":True,
            "source_weight_basis_columns":len(basis),"entries":entries,
            "geometric_equals_factor_times_copy2":factor,
            "geometric_payload_sha256":sha(geometric_path),
            "independence_witness_cuda":list(witness),
            "scope":"Both theta18 00010 D5 longitudinal120 lines exported with exact five raising checks and cyclic GPU typing. Copy1 is independent of geometric copy2. Physical Hom scale free; no C_sigma or selector claim."}
    out=BASE/"actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(out),factor,[x["D5_support"] for x in entries])


if __name__=="__main__":main()
