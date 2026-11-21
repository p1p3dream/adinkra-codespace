#!/usr/bin/env python3
"""Exact common-parameter split jets for the grade16 q1 and q3 extra copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import Counter
from pathlib import Path

import numpy as np

from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_selector_exterior_block_rotor import transform

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
RECEIPT = BASE / "actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_positive_q1():
    basis = weight_basis(18, highest("00100"), half_groups(0), half_groups(16))
    archive = ARCHIVE / "level18_00100_highest_weight_kernel_1.i16le"
    blob = archive.read_bytes()
    assert len(blob) == 2*len(basis)
    values = struct.unpack("<"+"h"*len(basis),blob)
    return {mask:value for mask,value in zip(basis,values) if value},archive


def read_positive_q3(copy):
    p=BASE/f"actual-image-curvature-fourform-grade16-q3-theta22-20100-copy{copy}-positive-D5.bin"
    blob=p.read_bytes()
    assert blob[:8]==b"P06G16L1"
    n=struct.unpack_from("<I",blob,8)[0]
    state=dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(n))
    assert len(state)==n
    return state,p


def save(label,height,state):
    path=BASE/f"actual-image-curvature-fourform-grade16-{label}-common-h{height}-split.bin"
    path.write_bytes(b"P06H16J1"+struct.pack("<I",len(state))+
                     b"".join(struct.pack("<Iq",mask,value)
                              for mask,value in sorted(state.items())))
    return str(path.relative_to(ROOT)),sha(path)


def main():
    gb=GAMMA.read_bytes()
    assert gb[:8]==b"SQPGATE1"
    gamma=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    I=np.eye(32,dtype=np.int64)
    clifford=gamma[0]@(gamma[1]+gamma[6])
    forward=I+clifford
    inverse=I-clifford
    assert np.array_equal(forward@inverse,2*I)
    rows=[]
    for label,q,theta,load in (
        ("q1-00100-copy1",1,18,read_positive_q1),
        ("q3-20100-copy1",3,22,lambda:read_positive_q3(1)),
        ("q3-20100-copy3",3,22,lambda:read_positive_q3(3)),
    ):
        source,path=load()
        assert all(mask.bit_count()==theta for mask in source)
        for root in (2,1,0):
            source=source_step(source,root,False)
        assert source
        d=32-theta
        formal=formal_from_theta(source,theta)
        assert all(mask.bit_count()==d for mask in formal)
        print(label,"formal",len(formal),flush=True)
        split=transform(formal,inverse)
        print(label,"split",len(split),flush=True)
        back=transform(split,forward)
        assert back=={mask:(1<<d)*value for mask,value in formal.items()}
        blocks=[]
        for n in sorted({(mask&65535).bit_count() for mask in split}):
            block={mask:value for mask,value in split.items() if (mask&65535).bit_count()==n}
            assert all(value%2==0 for value in block.values())
            physical={mask:value//2 for mask,value in block.items()}
            exponent=(q-1)+n-d//2
            assert exponent>=0 and exponent%2==0,(label,n,d,exponent)
            s_order=exponent//2
            height=n+2*s_order
            binary,binary_sha=save(label,height,physical)
            blocks.append({"radical_degree":n,"s_order":s_order,"height":height,
                           "terms":len(physical),"gcd":math.gcd(*physical.values()),
                           "first_cell":list(min(physical.items())),
                           "payload":binary,"payload_sha256":binary_sha})
        rows.append({"label":label,"q":q,"theta":theta,"formal_degree":d,
                     "positive_source_sha256":sha(path),"positive_lowered_support":len(source),
                     "formal_support":len(formal),"split_support":len(split),
                     "rotor_roundtrip":True,"common_parameter_scale":"1/2 from i_p(w1 wedge B)=B/2",
                     "blocks":blocks})
    report={"schema":"p06-grade16-q1-q3-common-parameter-jets-v1","passed":True,
            "parameter":"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
            "rows":rows,"gamma_sha256":sha(GAMMA),
            "source_q1_receipt_sha256":sha(BASE/"actual-image-curvature-fourform-grade16-q1-theta18-00100-copies.json"),
            "source_q3_receipt_sha256":sha(BASE/"actual-image-curvature-fourform-grade16-q3-theta22-20100-copies.json"),
            "scope":"Exact positive-source lowering, C/top transport, inverse/forward block Spin-rotor split jets and height profile for q1/q3 extra copies. No Fhat selector or full ten-dimensional kernel conclusion."}
    RECEIPT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(RECEIPT))


if __name__=="__main__":main()
